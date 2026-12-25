#include "GamgStudy.h"
#include "mesh/LogicalMeshView.h"
#include <petscksp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cstdlib>
#include <limits>
#include <vector>

// This file is linked only into the two diagnostic GAMG studies.
extern "C" PetscErrorCode __real_KSPSolve(KSP, Vec, Vec);
namespace gamg {
using Clock = std::chrono::steady_clock;
static int point, step;
static std::string prefix;
static std::vector<unsigned char> region;
static std::vector<PetscInt> permutation;

// A positive diagonal scaling bounds the spectral radius of the Jacobi
// iteration matrix B = I - D^-1 A by max_i (|B| w)_i / w_i. Refine the
// weights only when the ordinary row sums give a large bound.
struct Guard {
    // A diagonally dominant row gives a bound of two. Allow the usual
    // 10% Chebyshev margin before intervening. This is a trigger heuristic.
    static constexpr double trigger = 2.2;
    double upper = 0., seconds = 0.;
    int passes = 0;
    bool active = false;

    bool measure(PetscInt n, const PetscInt *rows, const PetscInt *cols, const PetscScalar *a)
    {
        std::vector<double> w(n,1.), next(n);
        for (int pass = 1; pass <= 5; ++pass) {
            double radius = 0.;
            for (PetscInt i = 0; i < n; ++i) {
                double diag = 0., sum = 0.;
                for (PetscInt k = rows[i]; k < rows[i+1]; ++k) {
                    if (PetscImaginaryPart(a[k]) != 0.) return false;
                    const double value = PetscRealPart(a[k]);
                    if (i == cols[k]) diag = value;
                    else sum += std::abs(value)*w[cols[k]];
                }
                if (!(diag > 0.) || !std::isfinite(diag)) return false;
                const double y = sum/diag;
                if (!std::isfinite(y)) return false;
                radius = std::max(radius,y/w[i]);
                next[i] = std::max(1.,y);
            }
            passes = pass;
            upper = 1. + radius;
            if (upper <= trigger) break;
            w.swap(next);
        }
        // Once explicit eigenvalues have been installed, keep refreshing
        // them on every changed matrix until this nonlinear attempt ends.
        active = active || upper > trigger;
        return true;
    }

    PetscErrorCode apply(KSP ksp, Mat A, PC pc)
    {
        const auto start = Clock::now();
        PetscBool ok;
        PetscCall(PetscObjectTypeCompare((PetscObject)pc,PCGAMG,&ok));
        PetscCheck(ok, PETSC_COMM_SELF, PETSC_ERR_SUP, "guard requires GAMG");
        PetscCall(PetscObjectTypeCompare((PetscObject)A,MATSEQAIJ,&ok));
        PetscCheck(ok, PETSC_COMM_SELF, PETSC_ERR_SUP, "guard requires sequential AIJ");
        const PetscInt *rows, *cols;
        const PetscScalar *a;
        PetscInt n;
        PetscCall(MatGetRowIJ(A,0,PETSC_FALSE,PETSC_FALSE,&n,&rows,&cols,&ok));
        PetscCheck(ok, PETSC_COMM_SELF, PETSC_ERR_SUP, "no CSR structure");
        PetscCall(MatSeqAIJGetArrayRead(A,&a));
        const bool valid = measure(n,rows,cols,a);
        PetscCall(MatSeqAIJRestoreArrayRead(A,&a));
        PetscCall(MatRestoreRowIJ(A,0,PETSC_FALSE,PETSC_FALSE,&n,&rows,&cols,&ok));
        PetscCheck(valid, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "expected real matrix with positive diagonal");
        seconds = std::chrono::duration<double>(Clock::now()-start).count();
        if (!active) return 0;
        PetscCall(KSPSetUp(ksp));
        PetscCall(PCSetUp(pc));
        PetscInt levels;
        PetscCall(PCMGGetLevels(pc,&levels));
        PetscCheck(levels > 1, PETSC_COMM_SELF, PETSC_ERR_SUP, "expected multilevel GAMG");
        KSP fine;
        PetscCall(PCMGGetSmoother(pc,levels-1,&fine));
        PetscCall(PetscObjectTypeCompare((PetscObject)fine,KSPCHEBYSHEV,&ok));
        PetscCheck(ok, PETSC_COMM_SELF, PETSC_ERR_SUP, "expected Chebyshev smoother");
        PC jacobi;
        PetscCall(KSPGetPC(fine,&jacobi));
        PetscCall(PetscObjectTypeCompare((PetscObject)jacobi,PCJACOBI,&ok));
        PetscCheck(ok, PETSC_COMM_SELF, PETSC_ERR_SUP, "expected Jacobi scaling");
        PCJacobiType type;
        PetscCall(PCJacobiGetType(jacobi,&type));
        PetscCheck(type == PC_JACOBI_DIAGONAL, PETSC_COMM_SELF, PETSC_ERR_SUP, "expected diagonal scaling");
        // Preserve PETSc's 0.1 : 1.1 interval ratio.
        PetscCall(KSPChebyshevSetEigenvalues(fine,upper,upper/11.));
        return 0;
    }
};

// Two symmetric positive definite systems with known scaled spectra.
// Exercise both sides of the trigger, refresh, reset and invalid input.
int testGuard()
{
    const PetscInt rows[] = {0,3,6,9}, cols[] = {0,1,2,0,1,2,0,1,2};
    PetscScalar low[] = {1,-.25,0, -.25,1,0, 0,0,1};
    const PetscScalar high[] = {1,.75,.75, .75,1,.75, .75,.75,1};
    Guard g;
    if (!g.measure(3,rows,cols,low) || g.active || g.passes != 1 || g.upper != 1.25) return 1;
    if (!g.measure(3,rows,cols,high) || !g.active || g.passes != 5 || g.upper != 2.5) return 1;
    if (!g.measure(3,rows,cols,low) || !g.active || g.upper != 1.25) return 1;
    g = {};
    if (!g.measure(3,rows,cols,low) || g.active) return 1;
    // Positive diagonal congruence preserves the scaled spectrum but
    // makes the first unweighted bound loose (1 + 0.75 * (2 + 4)).
    const PetscScalar scaled[] = {1,1.5,3, 1.5,4,6, 3,6,16};
    if (!g.measure(3,rows,cols,scaled) || !g.active || g.upper < 2.5 || g.upper >= 5.5) return 1;
    low[0] = 0.;
    if (g.measure(3,rows,cols,low)) return 1;
    low[0] = std::numeric_limits<double>::infinity();
    return g.measure(3,rows,cols,low) ? 1 : 0;
}

static Guard guard;
static bool guarded, timingOnly;

void beginSeriesPoint(int pose, bool enable)
{
    point = pose;
    step = 0;
    guard = {};
    guarded = enable;
    timingOnly = true;
}

void begin(const femm::mesh::LogicalMeshView &v, bool global, int pose, const std::string &capture, bool timing)
{
    point = pose;
    step = 0;
    guard = {};
    guarded = timingOnly = timing;
    if (timingOnly) return;
    prefix = capture;
    if (pose) return;
    std::size_t band;
    const auto local = v.templateOrdering(band);
    const auto full = v.cuthillMcKeeOrdering(v.buildAdjacency());
    const auto &order = global ? full : local;
    const auto &other = global ? local : full;
    region.assign(order.size(), 0);
    permutation.resize(order.size());
    for (std::size_t i = 0; i < order.size(); ++i)
        permutation.at(other[i]) = order[i]; // new PETSc row -> current row
    for (const auto &gap : v.airGaps())
        for (const auto &q : gap.quadraturePoints)
            for (auto node : q.nodes) region.at(order.at(node)) |= 1;
    std::vector<int> owner(order.size(), -1);
    double minAngle = 180., minArea = 1., maxArea = 0., minEdge = 1.;
    std::size_t obtuse = 0;
    for (std::size_t e = 0; e < v.elementCount(); ++e) {
        double x[3], y[3];
        v.elementCoordinates(e, x, y);
        const auto nodes = v.elementNodes(e);
        const int id = static_cast<int>(v.elementInstance(e));
        bool isObtuse = false;
        for (int i = 0; i < 3; ++i) {
            const auto j = (i+1)%3, k = (i+2)%3;
            const auto row = order.at(nodes[i]);
            if (owner[row] >= 0 && owner[row] != id) region[row] |= 2;
            owner[row] = id;
            const double ax = x[j]-x[i], ay = y[j]-y[i], bx = x[k]-x[i], by = y[k]-y[i];
            const double cross = std::abs(ax*by-ay*bx), dot = ax*bx+ay*by;
            minAngle = std::min(minAngle, std::atan2(cross,dot)*180./std::acos(-1.));
            isObtuse |= dot < 0.;
            minEdge = std::min(minEdge,std::hypot(ax,ay));
            minArea = std::min(minArea,cross/2);
            maxArea = std::max(maxArea,cross/2);
        }
        obtuse += isObtuse;
    }
    std::cout << "geometry nodes=" << order.size() << " triangles=" << v.elementCount()
              << " min_angle=" << minAngle << " min_edge_m=" << minEdge
              << " min_area_m2=" << minArea << " max_area_m2=" << maxArea
              << " obtuse=" << obtuse << std::endl;
}

static PetscErrorCode describe(PC pc, Mat A)
{
    PetscInt levels;
    PetscReal grid, op;
    PetscCall(PCMGGetLevels(pc, &levels));
    PetscCall(PCMGGetGridComplexity(pc, &grid, &op));
    std::cout << "hierarchy pose=" << point << " step=" << step << " grid=" << grid << " operator=" << op;
    for (int l = levels-1; l >= 0; --l) {
        KSP sub;
        Mat m;
        PetscInt n;
        MatInfo info;
        if (l) { PetscCall(PCMGGetSmoother(pc,l,&sub)); }
        else { PetscCall(PCMGGetCoarseSolve(pc,&sub)); }
        PetscCall(KSPGetOperators(sub,&m,nullptr));
        PetscCall(MatGetSize(m,&n,nullptr));
        PetscCall(MatGetInfo(m,MAT_LOCAL,&info));
        std::cout << " n" << l << "=" << n << " nz" << l << "=" << info.nz_used;
    }
    std::cout << std::endl;
    if (step || levels < 2) return 0;
    Mat P;
    PetscCall(PCMGGetInterpolation(pc,levels-1,&P));
    // First-level interpolation support. Count distinct coarse columns
    // touched by each population, including overlap at welds on the AGE.
    PetscInt rows, cols;
    PetscCall(MatGetSize(P,&rows,&cols));
    PetscCheck(rows == (PetscInt)region.size(), PETSC_COMM_SELF, PETSC_ERR_ARG_SIZ, "wrong fine grid");
    std::vector<unsigned char> touched(cols);
    int nodes[4]{}, nnz[4]{}, empty[4]{};
    double minDiag = PETSC_MAX_REAL, maxDiag = 0.;
    int positive = 0, negative = 0;
    double maxPositive = 0., minNegative = 0.;
    for (int i = 0; i < rows; ++i) {
        const PetscInt *ind;
        const PetscScalar *val;
        PetscInt count;
        PetscCall(MatGetRow(A,i,&count,&ind,&val));
        for (int j = 0; j < count; ++j) {
            double a = PetscRealPart(val[j]);
            if (ind[j] == i) {
                minDiag = std::min(minDiag,a);
                maxDiag = std::max(maxDiag,a);
            } else if (a > 0.) {
                ++positive;
                maxPositive = std::max(maxPositive,a);
            } else if (a < 0.) {
                ++negative;
                minNegative = std::min(minNegative,a);
            }
        }
        PetscCall(MatRestoreRow(A,i,&count,&ind,&val));
        PetscCall(MatGetRow(P,i,&count,&ind,&val));
        const auto r = region[i];
        nodes[r]++;
        int nonzero = 0;
        for (int j = 0; j < count; ++j)
            if (PetscAbsScalar(val[j]) > 0.) {
                touched.at(ind[j]) |= 1u << r;
                ++nonzero;
            }
        nnz[r] += nonzero;
        empty[r] += !nonzero;
        PetscCall(MatRestoreRow(P,i,&count,&ind,&val));
    }
    std::cout << "support pose=" << point << " min_diag=" << minDiag << " max_diag=" << maxDiag
              << " positive=" << positive << " negative=" << negative
              << " max_positive=" << maxPositive << " min_negative=" << minNegative;
    for (int r = 0; r < 4; ++r)
        std::cout << " rows" << r << "=" << nodes[r] << " empty" << r << "=" << empty[r]
                  << " entries" << r << "=" << nnz[r] << " cols" << r << "="
                  << std::count_if(touched.begin(),touched.end(),[r](unsigned char v){return v & (1u<<r);});
    std::cout << std::endl;
    return 0;
}

static PetscErrorCode solve(KSP ksp, Vec b, Vec x)
{
    if (timingOnly && !guarded) return __real_KSPSolve(ksp,b,x);
    Mat A;
    PC pc;
    PetscBool warm;
    PetscCall(KSPGetOperators(ksp,&A,nullptr));
    PetscCall(KSPGetPC(ksp,&pc));
    PetscCall(KSPGetInitialGuessNonzero(ksp,&warm));
    if (timingOnly) {
        PetscCall(guard.apply(ksp,A,pc));
        PetscCall(__real_KSPSolve(ksp,b,x));
        PetscInt iterations;
        PetscCall(KSPGetIterationNumber(ksp,&iterations));
        std::cout << std::setprecision(17) << "guard pose=" << point << " step=" << step++ << " active=" << guard.active
                  << " upper=" << guard.upper << " passes=" << guard.passes
                  << " bound_s=" << guard.seconds << " its=" << iterations << '\n';
        return 0;
    }
    PetscViewer viewer = nullptr;
    if (!prefix.empty()) {
        const auto file = prefix + "." + std::to_string(step);
        PetscCall(PetscViewerBinaryOpen(PETSC_COMM_SELF,file.c_str(),FILE_MODE_WRITE,&viewer));
        PetscCall(MatView(A,viewer));
        PetscCall(VecView(b,viewer));
        PetscCall(VecView(x,viewer));
        if (!step) {
            std::ofstream map(prefix+".map");
            map.exceptions(std::ios::failbit | std::ios::badbit);
            for (std::size_t i=0; i<region.size(); ++i)
                map << permutation[i] << ' ' << int(region[i]) << '\n';
        }
    }
    if (!point && !step) {
        PetscBool isGamg;
        PetscCall(PetscObjectTypeCompare((PetscObject)pc,PCGAMG,&isGamg));
        PetscCheck(isGamg, PETSC_COMM_SELF, PETSC_ERR_SUP, "study requires GAMG");
        PetscCall(PetscLogDefaultBegin());
    }
    PetscLogEvent apply, setup;
    PetscEventPerfInfo before{}, after{}, first{}, last{};
    PetscCall(PetscLogEventGetId("PCApply",&apply));
    PetscCall(PetscLogEventGetId("PCSetUp",&setup));
    PetscCheck(apply >= 0 && setup >= 0, PETSC_COMM_SELF, PETSC_ERR_SUP, "PETSc logging required");
    PetscCall(PetscLogEventGetPerfInfo(0,setup,&first));
    PetscCall(PetscLogEventGetPerfInfo(0,apply,&before));
    const auto start = Clock::now();
    if (guarded) PetscCall(guard.apply(ksp,A,pc));
    PetscCall(__real_KSPSolve(ksp,b,x));
    const auto done = Clock::now();
    PetscCall(PetscLogEventGetPerfInfo(0,apply,&after));
    PetscCall(PetscLogEventGetPerfInfo(0,setup,&last));
    if (viewer) {
        PetscCall(VecView(x,viewer));
        PetscCall(PetscViewerDestroy(&viewer));
    }
    PetscInt its;
    PetscReal rn, bn;
    KSPConvergedReason reason;
    PetscCall(KSPGetIterationNumber(ksp,&its));
    PetscCall(KSPGetConvergedReason(ksp,&reason));
    Vec residual;
    PetscCall(VecDuplicate(b,&residual));
    PetscCall(MatMult(A,x,residual));
    PetscCall(VecAXPY(residual,-1.,b));
    PetscCall(VecNorm(residual,NORM_2,&rn));
    // Measure the RHS independently, even on backends with stale cached norms.
    PetscScalar squared;
    PetscCall(VecDot(b,b,&squared));
    bn = std::sqrt(PetscRealPart(squared));
    PetscCall(VecDestroy(&residual));
    std::cout << "krylov pose=" << point << " step=" << step << " warm=" << warm
              << " its=" << its << " reason=" << int(reason) << " rhs=" << bn << " residual=" << rn
              << " true_rel=" << (bn ? rn/bn : rn)
              << " setup_s=" << last.time-first.time
              << " pc_s=" << after.time-before.time << " applies=" << after.count-before.count
              << " ksp_s=" << std::chrono::duration<double>(done-start).count() << std::endl;
    PetscCheck(reason > 0, PETSC_COMM_SELF, PETSC_ERR_NOT_CONVERGED, "Krylov failure");
    if (guarded)
        std::cout << "guard pose=" << point << " step=" << step << " active=" << guard.active
                  << " upper=" << guard.upper << " passes=" << guard.passes
                  << " bound_s=" << guard.seconds << std::endl;
    PetscCall(describe(pc,A));
    ++step;
    return 0;
}
static PetscErrorCode replaySteps(const std::string &file, bool permute, int count)
{
    std::ifstream map(file+".map");
    int label;
    PetscInt row;
    while (map >> row >> label) {
        PetscCheck(label >= 0 && label < 4, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED, "bad region");
        region.push_back(label);
        permutation.push_back(row);
    }
    auto sorted = permutation;
    std::sort(sorted.begin(),sorted.end());
    const PetscInt n = sorted.size();
    PetscCheck(map.eof() && n, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED, "missing map");
    for (PetscInt i=0; i<n; ++i)
        PetscCheck(sorted[i] == i, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED, "invalid permutation");
    IS index = nullptr;
    if (permute) {
        auto original = region;
        for (PetscInt i=0; i<n; ++i) region[i] = original[permutation[i]];
        PetscCall(ISCreateGeneral(PETSC_COMM_SELF,n,permutation.data(),PETSC_COPY_VALUES,&index));
        PetscCall(ISSetPermutation(index));
    }
    Mat A = nullptr;
    KSP ksp;
    PC pc;
    PetscCall(KSPCreate(PETSC_COMM_SELF,&ksp));
    PetscCall(KSPSetType(ksp,KSPCG));
    PetscCall(KSPGetPC(ksp,&pc));
    PetscCall(PCSetType(pc,PCGAMG));
    PetscCall(PCGAMGSetReuseInterpolation(pc,PETSC_TRUE));
    for (int i=0; i<count; ++i) {
        PetscViewer viewer;
        const auto path = file+"."+std::to_string(i);
        PetscCall(PetscViewerBinaryOpen(PETSC_COMM_SELF,path.c_str(),FILE_MODE_READ,&viewer));
        Mat next;
        PetscCall(MatCreate(PETSC_COMM_SELF,&next));
        PetscCall(MatSetType(next,MATSEQAIJ));
        PetscCall(MatLoad(next,viewer));
        PetscInt rows,cols;
        PetscCall(MatGetSize(next,&rows,&cols));
        PetscCheck(rows==n && cols==n, PETSC_COMM_SELF, PETSC_ERR_ARG_SIZ, "matrix and map disagree");
        if (index) {
            Mat reordered;
            PetscCall(MatPermute(next,index,index,&reordered));
            PetscCall(MatDestroy(&next));
            next = reordered;
        }
        if (!A) {
            A = next;
            PetscCall(KSPSetOperators(ksp,A,A));
        } else {
            // Keep the operator object across Newton steps just as in xfemm.
            PetscCall(MatCopy(next,A,DIFFERENT_NONZERO_PATTERN));
            PetscCall(MatDestroy(&next));
        }
        Vec b,x,ref;
        for (auto v : {&b,&x,&ref}) {
            PetscCall(VecCreateSeq(PETSC_COMM_SELF,n,v));
            PetscCall(VecLoad(*v,viewer));
            if (index) PetscCall(VecPermute(*v,index,PETSC_FALSE));
        }
        PetscCall(PetscViewerDestroy(&viewer));
        PetscReal initial, error, norm;
        PetscCall(VecNorm(x,NORM_2,&initial));
        PetscCall(KSPSetFromOptions(ksp));
        PetscCall(KSPSetTolerances(ksp,1.e-12,PETSC_DEFAULT,PETSC_DEFAULT,4000));
        PetscCall(KSPSetInitialGuessNonzero(ksp,initial ? PETSC_TRUE : PETSC_FALSE));
        PetscCall(KSPSetReusePreconditioner(ksp,PETSC_FALSE));
        PetscCall(solve(ksp,b,x));
        PetscCall(VecNorm(ref,NORM_2,&norm));
        PetscCall(VecAXPY(x,-1.,ref));
        PetscCall(VecNorm(x,NORM_2,&error));
        std::cout << "comparison step=" << i << " solution_rel=" << (norm ? error/norm : error) << std::endl;
        for (auto v : {&b,&x,&ref}) PetscCall(VecDestroy(v));
    }
    PetscCall(ISDestroy(&index));
    PetscCall(KSPDestroy(&ksp));
    PetscCall(MatDestroy(&A));
    return 0;
}

int replay(int argc, char **argv)
{
    guarded = std::string(argv[1]) == "--guard-replay";
    char *end = nullptr;
    const auto steps = argc == 5 ? std::strtol(argv[4], &end, 10) : 0L;
    if (argc != 5 || (std::string(argv[3]) != "same" && std::string(argv[3]) != "permuted")
        || *end || steps <= 0 || steps > std::numeric_limits<int>::max()) {
        std::cerr << "--replay ARCHIVE same|permuted STEPS\n";
        return 1;
    }
    std::cout << std::setprecision(17);
    if (PetscInitializeNoArguments()) return 1;
    const auto error = replaySteps(argv[2],std::string(argv[3])=="permuted",static_cast<int>(steps));
    return PetscFinalize() || error;
}
}
extern "C" PetscErrorCode __wrap_KSPSolve(KSP ksp, Vec b, Vec x)
{
    return gamg::solve(ksp,b,x);
}
