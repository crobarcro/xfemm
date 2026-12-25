/*
   PETSc-backed linear system backend implementation.

   The assembled system lives in PETSc sequential sparse matrices (complex
   scalar build) and is solved with a PETSc KSP.  The legacy array views
   exposed to the solvers (rhs, solution, scratch, node flags) are mirrored
   std::vector buffers that are copied to/from the PETSc vectors around the
   solve; this keeps the exact same access pattern the solvers use with the
   legacy linked-list implementation.
*/

#include "PetscLinearSystemBackend.h"

#include <petsc.h>

#if PETSC_VERSION_GE(3,22,0)
#include "PetscGamgGuard.h"
#endif

#ifdef XFEMM_PETSC_MEX
#include <mex.h>
#include <stdexcept>
#endif

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <type_traits>
#include <vector>

namespace femm {

namespace {

/** Initialize PETSc once per process, including when shared by MEX gateways. */
void ensure_petsc_initialized()
{
    PetscBool initialized = PETSC_FALSE;
    PetscInitialized(&initialized);
    if (!initialized)
    {
#ifdef XFEMM_PETSC_MEX
        // Keep the host's signal handlers. PETSc retains the argument list.
        static char program[] = "xfemm";
        static char noSignalHandler[] = "-no_signal_handler";
        static char *arguments[] = {program, noSignalHandler, nullptr};
        int argc = 2;
        char **argv = arguments;
        PetscBool finalized = PETSC_FALSE;
        PetscFinalized(&finalized);
        if (finalized || PetscInitialize(&argc, &argv, nullptr, nullptr))
            throw std::runtime_error("Could not initialize PETSc in the MEX host");

        // Prevent clearing the initializing gateway from unloading its
        // exit callback and finalizing PETSc while other gateways use it.
        mexLock();
#else
        PetscInitializeNoArguments();
#endif
        std::atexit([]() { PetscFinalize(); });
    }
}

template <typename Scalar> PetscScalar to_petsc(const Scalar &v);
template <> PetscScalar to_petsc<double>(const double &v) { return PetscCMPLX(v, 0.0); }
template <> PetscScalar to_petsc<CComplex>(const CComplex &v)
{
    return PetscCMPLX(v.re, v.im);
}

template <typename Scalar> Scalar from_petsc(const PetscScalar &s);
template <> double from_petsc<double>(const PetscScalar &s) { return PetscRealPart(s); }
template <> CComplex from_petsc<CComplex>(const PetscScalar &s)
{
    return CComplex(PetscRealPart(s), PetscImaginaryPart(s));
}

/** Value stored at the transposed position of a matrix in matrix slot k.
 *  M/Ms are complex-symmetric, Mh is Hermitian, Ma is anti-Hermitian. */
template <typename Scalar> PetscScalar symmetric_partner(const Scalar &v, int k);
template <> PetscScalar symmetric_partner<double>(const double &v, int /*k*/)
{
    return to_petsc(v);
}
template <> PetscScalar symmetric_partner<CComplex>(const CComplex &v, int k)
{
    switch (k)
    {
    case 1: return PetscCMPLX(v.re, -v.im); // conj
    case 3: return PetscCMPLX(-v.re, v.im); // -conj
    default: return PetscCMPLX(v.re, v.im);
    }
}

} // namespace

struct PetscImpl
{
    ~PetscImpl()
    {
        if (ksp) KSPDestroy(&ksp);
        if (rhs) VecDestroy(&rhs);
        if (sol) VecDestroy(&sol);
        if (A) MatDestroy(&A);
        if (Ah) MatDestroy(&Ah);
        if (As) MatDestroy(&As);
        if (Aa) MatDestroy(&Aa);
    }

    Mat A = nullptr;   // main matrix
    Mat Ah = nullptr;  // auxiliary Mh (harmonic Newton)
    Mat As = nullptr;  // auxiliary Ms
    Mat Aa = nullptr;  // auxiliary Ma
    Vec rhs = nullptr; // RHS vector (backs rhsBuf)
    Vec sol = nullptr; // solution vector (backs solBuf)
    KSP ksp = nullptr;

    std::vector<PetscScalar> rhsBuf;
    std::vector<PetscScalar> solBuf;

    std::vector<PetscInt> rowSizes;
    int n = 0;
    double precision = 1e-8;
    bool reusableMultigrid = false;
    bool guarded = false;
    MatrixAssemblyStatistics assembly;
    bool assembled = false;
    bool auxTouched = false;
};

namespace {

#if PETSC_VERSION_GE(3,22,0)
// Respect the options database, including options files and numbered level
// prefixes. Avoid marking individual user options as consumed by xfemm.
PetscErrorCode guard_allowed(KSP ksp, bool &allowed)
{
    allowed = false;
    PetscBool enabled = PETSC_TRUE;
    PetscCall(PetscOptionsGetBool(nullptr, nullptr, "-xfemm_gamg_guard", &enabled, nullptr));
    if (!enabled) return 0;
    PetscBool cg, scaled;
    PetscCall(PetscObjectTypeCompare((PetscObject)ksp, KSPCG, &cg));
    PetscCall(KSPGetDiagonalScale(ksp, &scaled));
    if (!cg || scaled) return 0;

    char *options = nullptr;
    PetscCall(PetscOptionsGetAll(nullptr, &options));
    if (!options) {
        allowed = true;
        return 0;
    }
    PetscCall(PetscStrtolower(options));
    allowed = !std::strstr(options, "-mg_") && !std::strstr(options, "-pc_mg_") &&
              !std::strstr(options, "-pc_gamg_type") && !std::strstr(options, "-pc_gamg_eigenvalues") &&
              !std::strstr(options, "-pc_gamg_esteig") && !std::strstr(options, "-pc_gamg_recompute_esteig") &&
              !std::strstr(options, "-pc_gamg_use_sa_esteig");
    PetscCall(PetscFree(options));
    return 0;
}

PetscErrorCode update_guard(PetscImpl &impl)
{
    PC pc;
    PetscBool gamg;
    PetscCall(KSPGetPC(impl.ksp, &pc));
    PetscCall(PetscObjectTypeCompare((PetscObject)pc, PCGAMG, &gamg));
    if (!gamg) {
        impl.guarded = false;
        return 0;
    }

    bool allowed, installed = false;
    PetscCall(guard_allowed(impl.ksp, allowed));
    if (allowed) {
        // create_matrix always uses serial AIJ. The weights are temporary.
        detail::GamgBound bound;
        bound.active = impl.guarded;
        bool valid;
        PetscCall(bound.scan(impl.A, valid));
        if (valid && bound.active)
            PetscCall(bound.install(impl.ksp, pc, installed));
    }

    if (impl.guarded && !installed) {
        // Explicit intervals live on the level KSP. Discard that hierarchy
        // if a caller opts out, supplies new options or changes to an
        // incompatible matrix after a guarded solve on this same backend.
        PetscCall(PCSetType(pc, PCNONE));
        PetscCall(PCSetType(pc, PCGAMG));
        if (impl.reusableMultigrid)
            PetscCall(PCGAMGSetReuseInterpolation(pc, PETSC_TRUE));
        PetscCall(PCSetFromOptions(pc));
        PetscCall(KSPSetOperators(impl.ksp, impl.A, impl.A));
    }
    impl.guarded = installed;
    return 0;
}
#endif

bool create_matrix(const PetscImpl &impl, Mat &mat)
{
    // Bandwidth measures the index span, not the number of neighbours.
    // A distant periodic or air-gap coupling can make the band very wide.
    // Reserve a modest stencil per row and allow growth without adding
    // structural zeros (periodic constraints traverse the stored entries).
    const PetscInt initial_nnz = std::min<PetscInt>(impl.n, PetscLinearSystemBackend<double>::DefaultRowCapacity);
    Mat created = nullptr;
    const PetscErrorCode ierr =
        MatCreateSeqAIJ(PETSC_COMM_SELF, impl.n, impl.n, initial_nnz,
                        impl.rowSizes.empty() ? nullptr : impl.rowSizes.data(), &created);
    if (ierr || MatSetOption(created, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE))
    {
        if (created) MatDestroy(&created);
        return false;
    }
    mat = created;
    return true;
}

Mat select_matrix(PetscImpl &impl, int matrix)
{
    Mat *slot = nullptr;
    switch (matrix)
    {
    case 1: slot = &impl.Ah; break;
    case 2: slot = &impl.As; break;
    case 3: slot = &impl.Aa; break;
    default: return impl.A;
    }
    if (!*slot && !create_matrix(impl, *slot)) return nullptr;
    return *slot;
}

/** Flush any pending MatSetValue buffers. */
void assemble(PetscImpl &impl)
{
    if (impl.assembled) return;
    Mat mats[] = {impl.A, impl.Ah, impl.As, impl.Aa};
    for (Mat m : mats)
        if (m)
        {
            using Clock = std::chrono::steady_clock;
            const auto start = Clock::now();
            MatAssemblyBegin(m, MAT_FINAL_ASSEMBLY);
            const auto middle = Clock::now();
            MatAssemblyEnd(m, MAT_FINAL_ASSEMBLY);
            const auto end = Clock::now();
            ++impl.assembly.count;
            impl.assembly.beginSeconds += std::chrono::duration<double>(middle - start).count();
            impl.assembly.endSeconds += std::chrono::duration<double>(end - middle).count();
        }
    impl.assembled = true;
}

} // namespace

// ---------------------------------------------------------------------------
// common (scalar-agnostic) interface
// ---------------------------------------------------------------------------

template <typename Scalar>
PetscLinearSystemBackend<Scalar>::PetscLinearSystemBackend()
    : m_impl(new PetscImpl)
{
    ensure_petsc_initialized();
}

template <typename Scalar>
PetscLinearSystemBackend<Scalar>::~PetscLinearSystemBackend() = default;

template <typename Scalar>
ScalarType PetscLinearSystemBackend<Scalar>::scalar_type() const
{
    return std::is_same<Scalar, double>::value ? ScalarType::Real : ScalarType::Complex;
}

template <typename Scalar>
bool PetscLinearSystemBackend<Scalar>::enableReusableMultigrid()
{
    if (m_impl->ksp || !std::is_same<Scalar, double>::value)
        return false;
    m_impl->reusableMultigrid = true;
    return true;
}

template <typename Scalar>
bool PetscLinearSystemBackend<Scalar>::createWithRowSizes(const std::vector<int> &sizes)
{
    if (m_impl->A || sizes.empty())
        return false;
    m_impl->rowSizes.assign(sizes.begin(), sizes.end());
    const bool ok = create(static_cast<int>(sizes.size()), 0);
    // The AIJ matrix owns its storage now. Release the temporary row hints.
    std::vector<PetscInt>().swap(m_impl->rowSizes);
    return ok;
}

template <typename Scalar>
bool PetscLinearSystemBackend<Scalar>::create(int dimension, int /*bandwidth*/,
                                              int /*node_count*/)
{
    PetscImpl &impl = *m_impl;
    // Re-creating a problem starts a new attempt. wipe() during a Newton
    // attempt deliberately retains the guarded hierarchy.
    if (impl.guarded) {
        if (KSPDestroy(&impl.ksp)) return false;
        impl.guarded = false;
    }
    impl.n = dimension;
    impl.assembly = {};
    impl.precision = 1e-8;
    impl.assembled = false;
    impl.auxTouched = false;

    m_rhsVec.assign(dimension, Scalar(0));
    m_solVec.assign(dimension, Scalar(0));
    m_scratchVec.assign(dimension, Scalar(0));
    m_nodeFlagVec.assign(dimension, -2);
    m_rhsView.assign(m_rhsVec.data(), static_cast<std::size_t>(dimension));
    m_solView.assign(m_solVec.data(), static_cast<std::size_t>(dimension));
    m_scratchView.assign(m_scratchVec.data(), static_cast<std::size_t>(dimension));
    m_nodeFlagView.assign(m_nodeFlagVec.data(), static_cast<std::size_t>(dimension));

    impl.rhsBuf.assign(dimension, PetscScalar(0));
    impl.solBuf.assign(dimension, PetscScalar(0));

    if (impl.A ? MatZeroEntries(impl.A) != 0 : !create_matrix(impl, impl.A))
        return false;

    if (!impl.rhs)
        VecCreateSeqWithArray(PETSC_COMM_SELF, 1, dimension,
                              impl.rhsBuf.data(), &impl.rhs);
    if (!impl.sol)
        VecCreateSeqWithArray(PETSC_COMM_SELF, 1, dimension,
                              impl.solBuf.data(), &impl.sol);

    if (!impl.ksp)
    {
        KSPCreate(PETSC_COMM_SELF, &impl.ksp);
    }
    // Bind the matrix to the KSP (3-argument form in all supported PETSc
    // releases; the preconditioner is rebuilt per solve via
    // KSPSetReusePreconditioner).
    KSPSetOperators(impl.ksp, impl.A, impl.A);

    // KSP/PC defaults.  Apply PETSc option-database overrides first, then
    // install the backend defaults for anything the user did not specify.
    // Real problems are symmetric positive definite (CG + ILU; Jacobi is too
    // weak for large machines with high permeability contrast); harmonic
    // problems are complex-symmetric non-Hermitian (BiCGStab + ILU).
    // Build aggregates for the assembled graph, including welded seams,
    // periodic constraints and the two sides of the moving air gap. The
    // native solver owns a fresh system per attempt, so no interpolation
    // survives a change of position, topology, ordering or a cold retry.
    if (impl.reusableMultigrid) {
        PC pc;
        if (KSPGetPC(impl.ksp, &pc) || PCSetType(pc, PCGAMG) ||
            PCGAMGSetReuseInterpolation(pc, PETSC_TRUE))
            return false;
    }
    if (KSPSetFromOptions(impl.ksp))
        return false;
    PetscBool hasKsp = PETSC_FALSE, hasPc = PETSC_FALSE;
    PetscOptionsHasName(nullptr, nullptr, "-ksp_type", &hasKsp);
    PetscOptionsHasName(nullptr, nullptr, "-pc_type", &hasPc);
    if (!hasKsp)
        KSPSetType(impl.ksp, std::is_same<Scalar, double>::value ? KSPCG : KSPBCGS);
    if (!hasPc && !impl.reusableMultigrid)
    {
        PC pc;
        KSPGetPC(impl.ksp, &pc);
        PCSetType(pc, PCILU);
        // Moderate fill reduces the number of Krylov iterations on large
        // machines (ILU(0) is markedly slower); shift zero pivots so that
        // degenerate (e.g. unconstrained) matrices are handled gracefully
        // instead of aborting the factorization.
        PCFactorSetLevels(pc, 3);
        PCFactorSetShiftType(pc, MAT_SHIFT_NONZERO);
    }

    return true;
}

template <typename Scalar>
MatrixAssemblyStatistics PetscLinearSystemBackend<Scalar>::assemblyStatistics() const
{
    auto stats = m_impl->assembly;
    MatInfo info{};
    if (m_impl->A && !MatGetInfo(m_impl->A, MAT_LOCAL, &info))
        stats.reallocations = static_cast<std::size_t>(info.mallocs);
    return stats;
}

template <typename Scalar>
int PetscLinearSystemBackend<Scalar>::dimension() const
{
    return m_impl->n;
}

template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::wipe()
{
    PetscImpl &impl = *m_impl;
    if (impl.A) MatZeroEntries(impl.A);
    if (impl.Ah) MatZeroEntries(impl.Ah);
    if (impl.As) MatZeroEntries(impl.As);
    if (impl.Aa) MatZeroEntries(impl.Aa);
    std::fill(m_rhsVec.begin(), m_rhsVec.end(), Scalar(0));
    impl.assembled = false;
}

template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::put(Scalar value, int row, int col,
                                           int matrix)
{
    PetscImpl &impl = *m_impl;
    if (matrix > 0) impl.auxTouched = true;
    Mat mat = select_matrix(impl, matrix);
    if (!mat) return;
    MatSetValue(mat, row, col, to_petsc<Scalar>(value), INSERT_VALUES);
    if (row != col)
        MatSetValue(mat, col, row, symmetric_partner<Scalar>(value, matrix), INSERT_VALUES);
    impl.assembled = false;
}

template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::add_to(Scalar value, int row, int col,
                                              int matrix)
{
    PetscImpl &impl = *m_impl;
    if (matrix > 0) impl.auxTouched = true;
    Mat mat = select_matrix(impl, matrix);
    if (!mat) return;
    MatSetValue(mat, row, col, to_petsc<Scalar>(value), ADD_VALUES);
    if (row != col)
        MatSetValue(mat, col, row, symmetric_partner<Scalar>(value, matrix), ADD_VALUES);
    impl.assembled = false;
}

template <typename Scalar>
Scalar PetscLinearSystemBackend<Scalar>::get(int row, int col, int matrix)
{
    PetscImpl &impl = *m_impl;
    if (matrix > 0 && !impl.auxTouched) return Scalar(0);
    if (matrix > 0) impl.auxTouched = true;
    Mat mat = select_matrix(impl, matrix);
    if (!mat) return Scalar(0);
    assemble(impl);
    PetscScalar v(0);
    MatGetValue(mat, row, col, &v);
    return from_petsc<Scalar>(v);
}

template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::for_each_matrix_entry(
    const std::function<void(int, int, Scalar)> &visitor)
{
    PetscImpl &impl = *m_impl;
    assemble(impl);
    for (PetscInt row = 0; row < impl.n; ++row) {
        const PetscInt *columns = nullptr;
        const PetscScalar *values = nullptr;
        PetscInt count = 0;
        MatGetRow(impl.A, row, &count, &columns, &values);
        for (PetscInt k = 0; k < count; ++k)
            if (columns[k] >= row)
                visitor(static_cast<int>(row), static_cast<int>(columns[k]),
                        from_petsc<Scalar>(values[k]));
        MatRestoreRow(impl.A, row, &count, &columns, &values);
    }
}

template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::set_value(int i, Scalar x)
{
    PetscImpl &impl = *m_impl;
    assemble(impl);

    // Capture the row, then restore before mutating the matrix.
    const PetscInt *cols = nullptr;
    const PetscScalar *vals = nullptr;
    PetscInt nnz = 0;
    MatGetRow(impl.A, i, &nnz, &cols, &vals);
    std::vector<std::pair<PetscInt, PetscScalar>> row;
    row.reserve(nnz);
    for (PetscInt j = 0; j < nnz; ++j) row.emplace_back(cols[j], vals[j]);
    MatRestoreRow(impl.A, i, &nnz, &cols, &vals);

    PetscScalar diag(0);
    for (const auto &e : row)
    {
        if (e.first == i)
        {
            diag = e.second;
            continue;
        }
        // b[k] -= A[k][i]*x  (A[k][i] == A[i][k] for the symmetric main matrix)
        m_rhsVec[e.first] -= from_petsc<Scalar>(e.second) * x;
        MatSetValue(impl.A, i, e.first, PetscScalar(0), INSERT_VALUES);
        MatSetValue(impl.A, e.first, i, PetscScalar(0), INSERT_VALUES);
    }
    m_rhsVec[i] = from_petsc<Scalar>(diag) * x;
    impl.assembled = false;
}

template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::constrain_periodic(int a, int b,
                                                          bool antiperiodic)
{
    PetscImpl &impl = *m_impl;
    assemble(impl);

    const PetscInt rows[2] = {a, b};
    const PetscInt *cols[2] = {nullptr, nullptr};
    const PetscScalar *vals[2] = {nullptr, nullptr};
    PetscInt nnz[2] = {0, 0};
    std::vector<std::pair<PetscInt, PetscScalar>> row[2];
    for (int r = 0; r < 2; ++r)
    {
        MatGetRow(impl.A, rows[r], &nnz[r], &cols[r], &vals[r]);
        row[r].reserve(nnz[r]);
        for (PetscInt j = 0; j < nnz[r]; ++j) row[r].emplace_back(cols[r][j], vals[r][j]);
        MatRestoreRow(impl.A, rows[r], &nnz[r], &cols[r], &vals[r]);
    }

    // Collect every column that couples to a or b.
    std::set<PetscInt> affected;
    for (int r = 0; r < 2; ++r)
        for (const auto &e : row[r])
            if (e.first != a && e.first != b) affected.insert(e.first);

    // Average the coupling rows/columns, mirroring the legacy transform.
    for (PetscInt k : affected)
    {
        PetscScalar v1(0), v2(0);
        for (const auto &e : row[0]) if (e.first == k) { v1 = e.second; break; }
        for (const auto &e : row[1]) if (e.first == k) { v2 = e.second; break; }
        const PetscScalar c = antiperiodic ? (v1 - v2) * 0.5 : (v1 + v2) * 0.5;
        const PetscScalar c2 = antiperiodic ? -c : c;
        MatSetValue(impl.A, a, k, c, INSERT_VALUES);
        MatSetValue(impl.A, k, a, c, INSERT_VALUES);
        MatSetValue(impl.A, b, k, c2, INSERT_VALUES);
        MatSetValue(impl.A, k, b, c2, INSERT_VALUES);
    }

    // Average the diagonal entries.
    PetscScalar da(0), db(0);
    for (const auto &e : row[0]) if (e.first == a) { da = e.second; break; }
    for (const auto &e : row[1]) if (e.first == b) { db = e.second; break; }
    const PetscScalar dc = (da + db) * 0.5;
    MatSetValue(impl.A, a, a, dc, INSERT_VALUES);
    MatSetValue(impl.A, b, b, dc, INSERT_VALUES);

    // Adjust the RHS.
    const Scalar ba = m_rhsVec[a];
    const Scalar bb = m_rhsVec[b];
    if (antiperiodic)
    {
        const Scalar c = (ba - bb) * 0.5;
        m_rhsVec[a] = c;
        m_rhsVec[b] = -c;
    }
    else
    {
        const Scalar c = (ba + bb) * 0.5;
        m_rhsVec[a] = c;
        m_rhsVec[b] = c;
    }
    impl.assembled = false;
}

template <typename Scalar>
ScalarView<Scalar> &PetscLinearSystemBackend<Scalar>::rhs() { return m_rhsView; }
template <typename Scalar>
const ScalarView<Scalar> &PetscLinearSystemBackend<Scalar>::rhs() const { return m_rhsView; }
template <typename Scalar>
ScalarView<Scalar> &PetscLinearSystemBackend<Scalar>::solution() { return m_solView; }
template <typename Scalar>
const ScalarView<Scalar> &PetscLinearSystemBackend<Scalar>::solution() const { return m_solView; }

template <typename Scalar>
ScalarView<int> &PetscLinearSystemBackend<Scalar>::node_flag() { return m_nodeFlagView; }
template <typename Scalar>
const ScalarView<int> &PetscLinearSystemBackend<Scalar>::node_flag() const { return m_nodeFlagView; }
template <typename Scalar>
ScalarView<Scalar> &PetscLinearSystemBackend<Scalar>::scratch() { return m_scratchView; }

template <typename Scalar>
bool PetscLinearSystemBackend<Scalar>::newton() const { return m_impl->auxTouched; }
template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::set_newton(bool b) { m_impl->auxTouched = b; }

template <typename Scalar>
double PetscLinearSystemBackend<Scalar>::precision() const { return m_impl->precision; }
template <typename Scalar>
void PetscLinearSystemBackend<Scalar>::set_precision(double p) { m_impl->precision = p; }

template <typename Scalar>
SolveReport PetscLinearSystemBackend<Scalar>::solve(const SolveOptions &options)
{
    PetscImpl &impl = *m_impl;
    SolveReport report;
    report.solver = "petsc";

    if (impl.auxTouched)
    {
        std::fprintf(stderr,
                     "xfemm PETSc backend: harmonic Newton problems (ACSolver=1) are "
                     "not yet supported; use XFEMM_SOLVER_BACKEND=legacy.\n");
        return report;
    }

    assemble(impl);

    if (options.tolerance > 0.0)
        impl.precision = options.tolerance;

    // Upload the RHS and set up the initial guess.  The initial guess is only
    // honoured when the caller requests a warm start; -ksp_type preonly
    // (direct solve) ignores the guess and rejects a nonzero-initial-guess
    // flag, so it is never advertised for preonly.
    // Direct writes to the backing buffers bypass PETSc's object state.
    // Restore each Vec after uploading to invalidate the preceding solve's
    // cached norms, including the denominator used in the residual report.
    PetscScalar *values = nullptr;
    if (VecGetArray(impl.rhs, &values)) return report;
    for (int i = 0; i < impl.n; ++i) values[i] = to_petsc<Scalar>(m_rhsVec[i]);
    if (VecRestoreArray(impl.rhs, &values)) return report;
    if (options.warm_start)
    {
        if (VecGetArray(impl.sol, &values)) return report;
        for (int i = 0; i < impl.n; ++i) values[i] = to_petsc<Scalar>(m_solVec[i]);
        if (VecRestoreArray(impl.sol, &values)) return report;
        KSPType ktype = nullptr;
        KSPGetType(impl.ksp, &ktype);
        const PetscBool useGuess =
            (ktype && std::strcmp(ktype, KSPPREONLY) != 0) ? PETSC_TRUE : PETSC_FALSE;
        KSPSetInitialGuessNonzero(impl.ksp, useGuess);
    }
    else
    {
        if (VecSet(impl.sol, PetscScalar(0))) return report;
        KSPSetInitialGuessNonzero(impl.ksp, PETSC_FALSE);
    }

    // Tolerances: honour explicit PETSc options, otherwise use the caller's.
    PetscBool hasRtol = PETSC_FALSE, hasMaxit = PETSC_FALSE;
    PetscOptionsHasName(nullptr, nullptr, "-ksp_rtol", &hasRtol);
    PetscOptionsHasName(nullptr, nullptr, "-ksp_max_it", &hasMaxit);
    PetscReal curRtol = 1e-5, curAtol = 1e-50, curDtol = 1e5;
    PetscInt curMaxit = 10000;
    KSPGetTolerances(impl.ksp, &curRtol, &curAtol, &curDtol, &curMaxit);
    const PetscReal rtol = hasRtol ? curRtol
                          : (options.tolerance > 0.0 ? options.tolerance : impl.precision);
    const PetscInt maxits = hasMaxit ? curMaxit
                          : (options.max_iterations > 0 ? options.max_iterations : 1000);
    if (KSPSetFromOptions(impl.ksp)) return report;
    KSPSetTolerances(impl.ksp, rtol, curAtol, curDtol, maxits);

    // Refresh numeric factors and Galerkin coarse matrices as permeability
    // changes. GAMG may retain interpolation, never the entire stale PC.
    KSPSetReusePreconditioner(impl.ksp, PETSC_FALSE);

#if PETSC_VERSION_GE(3,22,0)
    if (std::is_same<Scalar, double>::value && update_guard(impl))
        return report;
#endif
    const PetscErrorCode ierr = KSPSolve(impl.ksp, impl.rhs, impl.sol);
    if (ierr != 0)
    {
        report.converged = false;
        return report;
    }

    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    KSPGetConvergedReason(impl.ksp, &reason);
    PetscInt its = 0;
    KSPGetIterationNumber(impl.ksp, &its);
    PetscReal rnorm = 0.0;
    KSPGetResidualNorm(impl.ksp, &rnorm);
    PetscReal bnorm = 0.0;
    VecNorm(impl.rhs, NORM_2, &bnorm);

    report.converged = (reason > 0);
    report.iterations = static_cast<int>(its);
    report.relative_residual = (bnorm > 0.0) ? rnorm / bnorm : rnorm;

    // Download the solution.
    for (int i = 0; i < impl.n; ++i) m_solVec[i] = from_petsc<Scalar>(impl.solBuf[i]);

    return report;
}

template class PetscLinearSystemBackend<double>;
template class PetscLinearSystemBackend<CComplex>;

} // namespace femm
