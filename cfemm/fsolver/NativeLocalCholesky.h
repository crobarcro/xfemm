#ifndef FEMM_NATIVE_LOCAL_CHOLESKY_H
#define FEMM_NATIVE_LOCAL_CHOLESKY_H

#include "NativeLocalSchur.h"
#include "NativeTraceCholesky.h"

#include <cmath>
#include <climits>
#include <limits>

namespace femm {

// The private and coupling entries have already been constrained. The
// principal trace block and trace load are assembled once globally.
class NativeLocalCholesky {
    using Values = trace::Values;
    using Entry = std::pair<int, double>;
    using Columns = std::vector<std::vector<Entry>>;
    trace::Direct solver;

    // For P Kii P^T = L D L^T, Y = L^-1 P Kib. Form only -Y^T D^-1 Y.
    // Walk columns of Kib in trace order. After forward substitution
    // each row retains just the previous nonzero Y entries. No backward
    // substitution, dense recovery matrix or numerical dropping threshold.
    void gram(const Columns &coupling, Values &packed, NativeLocalTimings &times) const {
        const auto &f = solver.numeric();
        trace::require(!f.is_ll && !f.is_super && f.itype == CHOLMOD_INT &&
                       f.xtype == CHOLMOD_REAL && f.dtype == CHOLMOD_DOUBLE,
                       "expected real simplicial LDL factor");
        const auto *perm = static_cast<const int *>(f.Perm);
        const auto *p = static_cast<const int *>(f.p);
        const auto *nz = static_cast<const int *>(f.nz);
        const auto *i = static_cast<const int *>(f.i);
        const auto *a = static_cast<const double *>(f.x);
        const int n = static_cast<int>(f.n);
        std::vector<int> rank(n);
        for (int k = 0; k < n; ++k)
            rank[perm[k]] = k;
        Values work(n);
        Columns previous(n);
        for (std::size_t j = 0; j < coupling.size(); ++j) {
            for (const auto &entry : coupling[j])
                work[rank[entry.first]] = entry.second;
            auto *target = packed.data() + j*(j+1)/2;
            for (int k = 0; k < n; ++k) {
                const double v = work[k];
                if (v == 0.) continue;
                work[k] = 0.;
                const int first = p[k];
                for (int pos = first + 1; pos < first + nz[k]; ++pos)
                    work[i[pos]] -= v * a[pos];
                const double scaled = v / a[first];
                for (const auto &entry : previous[k])
                    target[entry.first] -= scaled * entry.second;
                target[j] -= scaled * v;
                previous[k].emplace_back(static_cast<int>(j), v);
                ++times.forwardEntries;
            }
        }
    }

public:
    NativeLocalCholesky(int order, bool simplicial) : solver(order, true, simplicial) {}

    Values solve(Values rhs) {
        trace::require(solver.numeric().n == rhs.size(), "wrong private solve dimension");
        return solver.apply(rhs.data());
    }

    // A zero panel width requests the sparse Gram update.
    trace::Result condense(const NativeLocalBlock &block, std::size_t width, Values &packed,
                           Values &load, NativeLocalTimings &times,
                           std::shared_ptr<const trace::Analysis> *cache = nullptr) {
        using namespace trace;
        const auto start = Clock::now();
        const auto n = block.interior;
        const auto b = block.rows.size() - n;
        require(n && n <= block.rows.size() && block.nodes.size() == block.rows.size() &&
                n <= INT_MAX && b <= INT_MAX && (!b || b < packed.max_size() / b),
                "invalid private block size");
        Pattern pattern;
        pattern.rows.assign(block.nodes.begin(), block.nodes.begin() + n);
        pattern.offsets.push_back(0);
        Values values, rhs(n);
        Columns coupling(b);
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] = block.rows[i].rhs;
            require(std::isfinite(rhs[i]), "invalid private load");
            for (const auto &entry : block.rows[i].upper) {
                const auto col = entry.first;
                require(i <= col && col < n+b && std::isfinite(entry.second), "invalid private entry");
                if (col < n) {
                    require(pattern.columns.size() == std::size_t(pattern.offsets.back())
                            ? col == i : col > std::size_t(pattern.columns.back()), "unordered private row");
                    pattern.columns.push_back(static_cast<int>(col));
                    values.push_back(entry.second);
                } else {
                    require(coupling[col-n].empty() || coupling[col-n].back().first != int(i),
                            "duplicate coupling");
                    coupling[col-n].emplace_back(static_cast<int>(i), entry.second);
                }
            }
            require(values.size() <= INT_MAX && values.size() > std::size_t(pattern.offsets.back()),
                    "invalid private diagonal or index range");
            pattern.offsets.push_back(static_cast<int>(values.size()));
        }
        for (std::size_t i = n; i < n+b; ++i)
            require(block.rows[i].upper.empty() && block.rows[i].rhs == 0., "trace must be global");
        times.conversion = seconds(start);
        auto r = solver.solve(pattern, values, rhs.data(), cache);
        auto clock = Clock::now();
        load.assign(b, 0.);
        for (std::size_t j = 0; j < b; ++j)
            for (auto e : coupling[j])
                load[j] -= e.second * r.x[e.first];
        times.load = r.solve + seconds(clock);
        packed.assign(b*(b+1)/2, 0.);
        if (!width) {
            clock = Clock::now();
            gram(coupling, packed, times);
            times.gram = seconds(clock);
        } else {
            for (std::size_t j = 0; j < b; j += width) {
                const auto count = std::min(width, b-j);
                Values panel(n*count);
                for (std::size_t c = 0; c < count; ++c)
                    for (auto e : coupling[j+c])
                        panel[c*n+e.first] = e.second;
                clock = Clock::now();
                const auto answer = solver.apply(panel.data(), count);
                times.panel += seconds(clock);
                clock = Clock::now();
                for (std::size_t c = 0; c < count; ++c)
                    for (std::size_t i = 0; i <= j+c; ++i)
                        for (auto e : coupling[i])
                            packed[(j+c)*(j+c+1)/2+i] -= e.second * answer[c*n+e.first];
                times.update += seconds(clock);
            }
        }
        for (double x : packed) require(std::isfinite(x), "non-finite Schur term");
        for (double x : load) require(std::isfinite(x), "non-finite reduced load");
        return r;
    }
};
} // namespace femm
#endif
