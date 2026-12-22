#ifndef FEMM_NATIVE_TRACE_CHOLESKY_H
#define FEMM_NATIVE_TRACE_CHOLESKY_H

// Internal to CHOLMOD-enabled builds and the standalone replay. One
// context per Newton attempt. Never share a mutable factor across solves.
#include <cholmod.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace femm { namespace trace {

using Clock = std::chrono::steady_clock;
using Values = std::vector<double>;

inline void require(bool ok, const char *message)
{
    if (!ok) throw std::runtime_error(message);
}

inline double seconds(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Pattern {
    std::vector<int> rows, offsets, columns;
    bool operator==(const Pattern &other) const {
        return rows == other.rows && offsets == other.offsets && columns == other.columns;
    }
};

struct Result {
    Values x;
    int iterations = 0, analyses = 0;
    std::size_t factorEntries = 0, factorSlots = 0;
    double setup = 0., factor = 0., solve = 0., total = 0.;
};

class Direct {
    cholmod_common common{};
    cholmod_factor *factor = nullptr;
    Pattern previous;
    bool reuse;
    int order;
    std::size_t entries = 0;
public:
    Direct(int ordering = CHOLMOD_AMD, bool cache = true, bool ldl = false) : reuse(cache), order(ordering) {
        require(cholmod_start(&common), "CHOLMOD initialization failed");
        common.nmethods = 1;
        common.method[0].ordering = order;
        common.postorder = order != CHOLMOD_NATURAL;
        common.supernodal = ldl ? CHOLMOD_SIMPLICIAL : CHOLMOD_SUPERNODAL;
        common.final_ll = !ldl;
        common.print = 0;
    }
    Direct(const Direct &) = delete;
    Direct &operator=(const Direct &) = delete;
    ~Direct() {
        cholmod_free_factor(&factor, &common);
        cholmod_finish(&common);
    }

    // Internal access for the local LDLᵀ Schur experiment only.
    const cholmod_factor &numeric() const { return *factor; }

    Values apply(double *rhs, std::size_t width = 1) {
        require(factor && width && factor->n && width <= Values{}.max_size() / factor->n,
                "invalid triangular solve size");
        cholmod_dense b{};
        b.nrow = b.d = factor->n;
        b.ncol = width;
        b.nzmax = b.d * width;
        b.x = rhs;
        b.xtype = CHOLMOD_REAL;
        b.dtype = CHOLMOD_DOUBLE;
        Values answer(b.nzmax);
        cholmod_dense *x = cholmod_solve(CHOLMOD_A, factor, &b, &common);
        require(x != nullptr, "CHOLMOD solve failed");
        const auto *solution = static_cast<const double *>(x->x);
        std::copy_n(solution, answer.size(), answer.begin());
        cholmod_free_dense(&x, &common);
        return answer;
    }

    Result solve(Pattern &pattern, Values &values, double *rhs) {
        Result r;
        const auto start = Clock::now();
        // The captured upper triangle by row is lower CSC without a copy.
        cholmod_sparse a{};
        a.nrow = a.ncol = pattern.rows.size();
        a.nzmax = values.size();
        a.p = pattern.offsets.data();
        a.i = pattern.columns.data();
        a.x = values.data();
        a.packed = a.sorted = 1;
        a.stype = -1;
        a.itype = CHOLMOD_INT;
        a.xtype = CHOLMOD_REAL;
        a.dtype = CHOLMOD_DOUBLE;
        if (!reuse || !factor || !(previous == pattern)) {
            cholmod_free_factor(&factor, &common);
            factor = cholmod_analyze(&a, &common);
            require(factor && common.status == CHOLMOD_OK && factor->ordering == order,
                    "requested symbolic ordering unavailable");
            if (reuse) previous = pattern;
            const auto *counts = static_cast<const int *>(factor->ColCount);
            entries = std::accumulate(counts, counts + pattern.rows.size(), std::size_t{});
            r.analyses = 1;
        }
        r.setup = seconds(start);
        const auto numeric = Clock::now();
        require(cholmod_factorize(&a, factor, &common) && common.status == CHOLMOD_OK &&
                factor->minor == a.nrow, "CHOLMOD factorization failed");
        require(bool(factor->is_ll) == bool(common.final_ll) &&
                bool(factor->is_super) == (common.supernodal == CHOLMOD_SUPERNODAL),
                "unexpected CHOLMOD factor type");
        // Simplicial LDL can succeed on an indefinite matrix. Apply the
        // native private-factor test to D in the original diagonal scale.
        if (!factor->is_ll) {
            const auto *permutation = static_cast<const int *>(factor->Perm);
            const auto *offsets = static_cast<const int *>(factor->p);
            const auto *lower = static_cast<const double *>(factor->x);
            for (std::size_t k = 0; k < factor->n; ++k) {
                const double d = lower[offsets[k]];
                const double original = values[pattern.offsets[permutation[k]]];
                require(std::isfinite(d) &&
                        d > 64.*std::numeric_limits<double>::epsilon()*std::abs(original),
                        "CHOLMOD factorization failed");
            }
        }
        r.factor = seconds(numeric);
        r.factorEntries = entries;
        r.factorSlots = factor->is_super ? factor->xsize : factor->nzmax;
        const auto solveStart = Clock::now();
        r.x = apply(rhs);
        r.solve = seconds(solveStart);
        r.total = seconds(start);
        return r;
    }
};

}} // namespace femm::trace

#endif
