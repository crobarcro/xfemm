#ifndef FEMM_NATIVE_TRACE_CHOLESKY_H
#define FEMM_NATIVE_TRACE_CHOLESKY_H

// Internal to CHOLMOD-enabled builds and the standalone replay. One
// context per Newton attempt. Never share a mutable factor across solves.
#include <cholmod.h>
#include <chrono>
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
        r.factor = seconds(numeric);
        r.factorEntries = entries;
        r.factorSlots = factor->is_super ? factor->xsize : factor->nzmax;
        const auto solveStart = Clock::now();
        cholmod_dense b{};
        b.nrow = b.d = b.nzmax = pattern.rows.size();
        b.ncol = 1;
        b.x = rhs;
        b.xtype = CHOLMOD_REAL;
        b.dtype = CHOLMOD_DOUBLE;
        cholmod_dense *x = cholmod_solve(CHOLMOD_A, factor, &b, &common);
        require(x != nullptr, "CHOLMOD solve failed");
        const auto *solution = static_cast<const double *>(x->x);
        r.x.assign(solution, solution + pattern.rows.size());
        cholmod_free_dense(&x, &common);
        r.solve = seconds(solveStart);
        r.total = seconds(start);
        return r;
    }
};

}} // namespace femm::trace

#endif
