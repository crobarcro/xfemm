// Internal PETSc implementation shared with the isolated benchmark driver.
#pragma once

#include <petscksp.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace femm {
namespace detail {

// A positive diagonal scaling bounds the spectral radius of the Jacobi
// iteration matrix B = I - D^-1 A by max_i (|B| w)_i / w_i. Refine the
// weights only when the ordinary row sums give a large bound.
struct GamgBound {
    // A diagonally dominant row gives a bound of two. Allow the usual
    // 10% Chebyshev margin before intervening. This is a trigger heuristic.
    static constexpr double trigger = 2.2;
    double upper = 0.;
    int passes = 0;
    bool active = false;
    std::vector<double> w, next;

    bool measure(PetscInt n, const PetscInt *rows, const PetscInt *cols, const PetscScalar *a)
    {
        w.assign(n, 1.);
        next.resize(n);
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

    // Read the assembled serial AIJ operator without changing its state.
    PetscErrorCode scan(Mat A, bool &valid)
    {
        valid = false;
        PetscBool ok;
        const PetscInt *rows = nullptr, *cols = nullptr;
        const PetscScalar *a = nullptr;
        PetscInt n;
        PetscCall(MatGetSize(A, &n, nullptr));
        // Allocate before acquiring PETSc views.
        w.reserve(n);
        next.reserve(n);
        PetscCall(MatGetRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &rows, &cols, &ok));
        if (!ok) return 0;
        PetscErrorCode err = MatSeqAIJGetArrayRead(A, &a);
        if (!err) {
            valid = measure(n, rows, cols, a);
            err = MatSeqAIJRestoreArrayRead(A, &a);
        }
        PetscCall(MatRestoreRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &rows, &cols, &ok));
        return err;
    }

    // Inspect the actual hierarchy only after the bound triggers. A small
    // problem may simply have a coarse solver and no smoother.
    PetscErrorCode install(KSP ksp, PC pc, bool &installed) const
    {
        installed = false;
        PetscCall(KSPSetUp(ksp));
        PetscCall(PCSetUp(pc));
        PetscInt levels;
        PetscCall(PCMGGetLevels(pc, &levels));
        if (levels < 2) return 0;
        KSP fine;
        PetscCall(PCMGGetSmoother(pc, levels-1, &fine));
        PetscBool ok;
        PetscCall(PetscObjectTypeCompare((PetscObject)fine, KSPCHEBYSHEV, &ok));
        if (!ok) return 0;
        PC jacobi;
        PetscCall(KSPGetPC(fine, &jacobi));
        PetscCall(PetscObjectTypeCompare((PetscObject)jacobi, PCJACOBI, &ok));
        if (!ok) return 0;
        PCJacobiType type;
        PetscCall(PCJacobiGetType(jacobi, &type));
        if (type != PC_JACOBI_DIAGONAL) return 0;
        // Preserve PETSc's default 0.1 : 1.1 interval ratio.
        PetscCall(KSPChebyshevSetEigenvalues(fine, upper, upper/11.));
        installed = true;
        return 0;
    }
};

} // namespace detail
} // namespace femm
