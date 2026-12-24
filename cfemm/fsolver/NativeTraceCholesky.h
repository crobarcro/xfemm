#ifndef FEMM_NATIVE_TRACE_CHOLESKY_H
#define FEMM_NATIVE_TRACE_CHOLESKY_H

// Internal to CHOLMOD-enabled builds and the standalone replay. One
// context per Newton attempt. Never share a mutable factor across solves.
#include "NativeCholmod.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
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

// Only the simplicial symbolic pattern may cross a Newton step. A
// numeric solve always owns an independent copy and its own workspace.
struct Analysis {
    Pattern key;
    std::shared_ptr<cholmod_factor> plan;
    std::size_t bytes() const {
        return (key.rows.size() + key.columns.size() + key.offsets.size() +
                2 * plan->n) * sizeof(int);
    }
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
        require(cholmod().start(&common), "CHOLMOD initialization failed");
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
        cholmod().free_factor(&factor, &common);
        cholmod().finish(&common);
    }

    // Internal access for the local LDLᵀ Schur experiment only.
    const cholmod_factor &numeric() const {
        require(factor && factor->xtype == CHOLMOD_REAL, "missing numerical factor");
        return *factor;
    }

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
        cholmod_dense *x = cholmod().solve(CHOLMOD_A, factor, &b, &common);
        require(x != nullptr, "CHOLMOD solve failed");
        const auto *solution = static_cast<const double *>(x->x);
        for (std::size_t j = 0; j < width; ++j)
            std::copy_n(solution + j*x->d, b.nrow, answer.begin() + j*b.nrow);
        cholmod().free_dense(&x, &common);
        return answer;
    }

    Result solve(Pattern &pattern, Values &values, double *rhs,
                 std::shared_ptr<const Analysis> *cache = nullptr) {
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
        if (cache || !reuse || !factor || !(previous == pattern)) {
            cholmod().free_factor(&factor, &common);
            if (cache && *cache && (*cache)->plan->ordering == order && (*cache)->key == pattern) {
                factor = cholmod().copy_factor((*cache)->plan.get(), &common);
                require(factor && common.status == CHOLMOD_OK, "symbolic copy failed");
            } else {
                factor = cholmod().analyze(&a, &common);
                require(factor && common.status == CHOLMOD_OK && factor->ordering == order,
                        "requested symbolic ordering unavailable");
                if (cache) {
                    require(!factor->is_super && factor->xtype == CHOLMOD_PATTERN,
                            "expected simplicial symbolic factor");
                    auto analysis = std::make_shared<Analysis>();
                    analysis->key = pattern;
                    analysis->plan.reset(cholmod().copy_factor(factor, &common), [](cholmod_factor *p) {
                        cholmod_common workspace{};
                        cholmod().start(&workspace);
                        cholmod().free_factor(&p, &workspace);
                        cholmod().finish(&workspace);
                    });
                    require(analysis->plan && common.status == CHOLMOD_OK, "symbolic copy failed");
                    *cache = std::move(analysis);
                } else if (reuse) previous = pattern;
                r.analyses = 1;
            }
            const auto *counts = static_cast<const int *>(factor->ColCount);
            entries = std::accumulate(counts, counts + pattern.rows.size(), std::size_t{});
        }
        r.setup = seconds(start);
        const auto numeric = Clock::now();
        require(cholmod().factorize(&a, factor, &common) && common.status == CHOLMOD_OK &&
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
