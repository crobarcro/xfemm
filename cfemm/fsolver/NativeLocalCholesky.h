#ifndef FEMM_NATIVE_LOCAL_CHOLESKY_H
#define FEMM_NATIVE_LOCAL_CHOLESKY_H

#include "NativeLocalSchur.h"
#include "NativeTraceCholesky.h"

#include <algorithm>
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

    // In a filled simplicial LDL factor every later row below a pivot
    // is an ancestor. Rebuild the parent links for this numeric factor
    // and take the union of paths from the current coupling column.
    struct PivotReach {
        std::vector<int> parent, seen, active;

        void build(int n, const int *p, const int *nz, const int *row) {
            parent.assign(n, n);
            seen.assign(n, -1);
            for (int k = 0; k < n; ++k) {
                if (nz[k] > 1) {
                    parent[k] = *std::min_element(row+p[k]+1, row+p[k]+nz[k]);
                    trace::require(parent[k] > k && parent[k] < n, "invalid LDL parent");
                }
            }
        }

        void scatter(int column, const std::vector<Entry> &entries,
                     const std::vector<int> &rank, Values &work) {
            active.clear();
            const int n = static_cast<int>(parent.size());
            for (const auto &entry : entries) {
                int k = rank[entry.first];
                work[k] = entry.second;
                while (k != n && seen[k] != column) {
                    seen[k] = column;
                    active.push_back(k);
                    k = parent[k];
                }
            }
            // Preserve the full scan's floating-point accumulation order.
            std::sort(active.begin(), active.end());
        }
    };

    // For P Kii P^T = L D L^T, Y = L^-1 P Kib. Form only -Y^T D^-1 Y.
    // Walk columns of Kib in trace order. After forward substitution
    // each row retains just the previous nonzero Y entries. No backward
    // substitution, dense recovery matrix or numerical dropping threshold.
    template<bool sparse>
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
        PivotReach reach;
        if constexpr (sparse) reach.build(n, p, nz, i);
        Values work(n);
        Columns previous(n);
        for (std::size_t j = 0; j < coupling.size(); ++j) {
            int count = n;
            if constexpr (sparse) {
                reach.scatter(static_cast<int>(j), coupling[j], rank, work);
                count = static_cast<int>(reach.active.size());
                times.visits += count;
            } else {
                for (const auto &entry : coupling[j])
                    work[rank[entry.first]] = entry.second;
            }
            auto *target = packed.data() + j*(j+1)/2;
            for (int index = 0; index < count; ++index) {
                const int k = sparse ? reach.active[index] : index;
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

    // An uninterrupted row needs only a start column and doubles. Store
    // additional start offsets only at holes. Never pad or multiply by
    // artificial zeros. Each destination sees the same pivot sequence.
    struct Runs {
        struct Break { int offset, column; };
        int first = 0, last = -1;
        Values values;
        std::vector<Break> breaks;

        void subtract(double *target, double scaled, int column, double value) {
            int begin = 0, dest = first;
            const auto apply = [&](int end) {
                for (int i = begin; i < end; ++i)
                    target[dest+(i-begin)] -= scaled * values[i];
            };
            const int count = static_cast<int>(values.size());
            for (const auto &b : breaks) {
                apply(b.offset);
                begin = b.offset;
                dest = b.column;
            }
            apply(count);
            if (!count) first = column;
            else if (last+1 != column) breaks.push_back({count, column});
            last = column;
            values.push_back(value);
        }
    };

    // Separate the triangular solve from the packed rank-one updates.
    // A reach is recomputed for each current numeric factor. Every entry
    // below a column diagonal is an ancestor in the filled LDL tree.
    // Visit in pivot order, including structural zeros, and drop only
    // exact zeros, preserving the original accumulation order.
    // Compile the same sparse loops with or without the inner clocks
    // and work counters. The enclosing per-block Gram timer stays on.
    template<bool reach, bool runs, bool profile = true>
    void twoPassGram(const Columns &coupling, Values &packed, NativeLocalTimings &times) const {
        using namespace trace;
        const auto &f = solver.numeric();
        require(!f.is_ll && !f.is_super && f.itype == CHOLMOD_INT &&
                f.xtype == CHOLMOD_REAL && f.dtype == CHOLMOD_DOUBLE, "expected real simplicial LDL factor");
        const auto *perm = static_cast<const int *>(f.Perm);
        const auto *p = static_cast<const int *>(f.p);
        const auto *nz = static_cast<const int *>(f.nz);
        const auto *row = static_cast<const int *>(f.i);
        const auto *a = static_cast<const double *>(f.x);
        const int n = static_cast<int>(f.n);
        std::vector<int> rank(n);
        for (int k = 0; k < n; ++k) rank[perm[k]] = k;
        PivotReach paths;
        if constexpr (reach) paths.build(n, p, nz, row);
        auto &active = paths.active;
        Values work(n);
        Columns previous(runs ? 0 : n);
        std::vector<Runs> spans(runs ? n : 0);
        for (int j = 0; j < static_cast<int>(coupling.size()); ++j) {
            Clock::time_point start, middle;
            if constexpr (profile) start = Clock::now();
            if constexpr (reach) {
                paths.scatter(j, coupling[j], rank, work);
            } else {
                active.clear();
                for (const auto &entry : coupling[j])
                    work[rank[entry.first]] = entry.second;
            }
            const auto propagate = [&](int k) {
                for (int pos = p[k]+1; pos < p[k]+nz[k]; ++pos)
                    work[row[pos]] -= work[k] * a[pos];
            };
            if constexpr (reach) {
                if constexpr (profile) times.visits += active.size();
                for (int k : active)
                    if (work[k] != 0.) propagate(k);
            } else {
                if constexpr (profile) times.visits += n;
                for (int k = 0; k < n; ++k) {
                    if (work[k] == 0.) continue;
                    active.push_back(k);
                    propagate(k);
                }
            }
            if constexpr (profile) middle = Clock::now();
            auto *target = packed.data() + std::size_t(j)*(j+1)/2;
            for (int k : active) {
                const double v = work[k];
                if (v == 0.) continue;
                work[k] = 0.;
                const double scaled = v / a[p[k]];
                if constexpr (runs) {
                    if constexpr (profile) times.products += spans[k].values.size()+1;
                    spans[k].subtract(target, scaled, j, v);
                } else {
                    if constexpr (profile) times.products += previous[k].size()+1;
                    for (const auto &entry : previous[k])
                        target[entry.first] -= scaled * entry.second;
                    previous[k].emplace_back(j, v);
                }
                target[j] -= scaled * v;
                if constexpr (profile) ++times.forwardEntries;
            }
            if constexpr (profile) {
                times.product += seconds(middle);
                times.forward += std::chrono::duration<double>(middle-start).count();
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
                           std::shared_ptr<const trace::Analysis> *cache = nullptr,
                           GramStudy study = GramStudy::Off) {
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
            if (study == GramStudy::Off)
                gram<false>(coupling, packed, times);
            else if (study == GramStudy::FusedReach)
                gram<true>(coupling, packed, times);
            else if (study == GramStudy::TwoPass)
                twoPassGram<true, false, false>(coupling, packed, times);
            else if (study == GramStudy::Reach)
                twoPassGram<true, false>(coupling, packed, times);
            else if (study == GramStudy::Combined)
                twoPassGram<true, true>(coupling, packed, times);
            else if (study == GramStudy::Runs)
                twoPassGram<false, true>(coupling, packed, times);
            else
                twoPassGram<false, false>(coupling, packed, times);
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
