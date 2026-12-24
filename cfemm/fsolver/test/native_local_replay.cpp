// Isolated local elimination on real 42-tile Newton systems.
// All candidates receive the same input and the original interface vector.
#include "LocalArchive.h"
#include "NativeLocalCholesky.h"

#include <array>
#include <tuple>
#include <iomanip>
#include <iostream>
#include <memory>

namespace {
using namespace femm;
using namespace femm::trace;
using xfemm_test::LocalArchive;

struct Tile {
    NativeLocalBlock block;
    Values schur, load;
};

struct Step {
    unsigned point, iteration, correction;
    Values field;
    std::array<Tile, 42> tiles;
};

template<typename T = std::uint32_t> T get(std::istream &in) {
    T value;
    in.read(reinterpret_cast<char *>(&value), sizeof(value));
    return value;
}

Step read(std::istream &in) {
    Step s;
    for (unsigned id = 0; id < s.tiles.size(); ++id) {
        require(get(in) == LocalArchive::Block && get(in) == id, "missing or reordered tile");
        auto &tile = s.tiles[id];
        auto &block = tile.block;
        const auto n = get(in), b = get(in);
        require(n && n <= 10000 && b && b <= 512, "unsupported local dimensions");
        block.interior = n;
        block.rows.resize(n+b);
        for (unsigned i = 0; i < n+b; ++i) {
            const auto node = get(in);
            require(node < 250000 && (!i || i == n || node > block.nodes.back()), "bad row map");
            block.nodes.push_back(node);
            auto &row = block.rows[i];
            row.rhs = get<double>(in);
            const auto count = get(in);
            require(std::isfinite(row.rhs) && count < 256 &&
                    (i < n ? count > 0 : count == 0 && row.rhs == 0.), "invalid local row");
            row.upper.reserve(count);
            for (unsigned k = 0; k < count; ++k) {
                const unsigned j = get(in);
                const double a = get<double>(in);
                require(j < n+b && (k ? row.upper.back().first < j : i == j) &&
                        std::isfinite(a), "invalid local entry");
                row.upper.emplace_back(j,a);
            }
        }
        tile.load.resize(b);
        tile.schur.resize(b*(b+1)/2);
        for (unsigned j = 0; j < b; ++j) {
            tile.load[j] = get<double>(in);
            in.read(reinterpret_cast<char *>(&tile.schur[j*(j+1)/2]), (j+1)*sizeof(double));
        }
    }
    require(get(in) == LocalArchive::Step, "missing recovery");
    s.point = get(in);
    s.iteration = get(in);
    s.correction = get(in);
    require(s.correction <= 1 && get(in) == s.tiles.size(), "invalid Newton header");
    const auto rows = get(in), boundary = get(in);
    // Accept archives captured on either side of the Tangle precision upgrade.
    require((rows == 101736 && boundary == 5214) || (rows == 240948 && boundary == 5982) ||
            (rows == 102462 && boundary == 5430) || (rows == 243108 && boundary == 6048) ||
            (rows == 101784 && boundary == 5340) || (rows == 240906 && boundary == 6120),
            "unexpected machine");
    std::vector<int> ownership(rows,-1);
    for (unsigned j = 0; j < boundary; ++j) {
        const auto row = get(in);
        require(row < rows && ownership[row] == -1, "duplicate trace node");
        ownership[row] = 1;
    }
    for (const auto &t : s.tiles) {
        const auto &b = t.block;
        for (std::size_t i = 0; i < b.nodes.size(); ++i) {
            const auto row = b.nodes[i];
            require(row < rows && ownership[row] == (i < b.interior ? -1 : 1), "incorrect tile ownership");
            if (i < b.interior) ownership[row] = 0;
        }
    }
    require(std::find(ownership.begin(),ownership.end(),-1) == ownership.end(), "unowned row");
    s.field.resize(rows);
    in.read(reinterpret_cast<char *>(s.field.data()), rows*sizeof(double));
    for (double x : s.field) require(std::isfinite(x), "bad field");
    return s;
}

double relative(const Values &actual, const Values &ref) {
    require(actual.size() == ref.size(), "wrong result dimensions");
    double error = 0., norm = 0.;
    for (std::size_t i = 0; i < ref.size(); ++i) {
        const auto delta = actual[i] - ref[i];
        error += delta * delta;
        norm += ref[i] * ref[i];
    }
    const auto ratio = std::sqrt(error / (norm ? norm : 1.));
    require(std::isfinite(norm) && std::isfinite(ratio), "non-finite comparison");
    return ratio;
}

struct Stats {
    unsigned count = 0, analyses = 0;
    std::size_t n = 0, b = 0, entries = 0, forward = 0;
    double total = 0., setup = 0., factor = 0., load = 0., panel = 0., update = 0., gram = 0.;
    double recovery = 0., conversion = 0., schurError = 0., loadError = 0., fieldError = 0., residual = 0.;

    void validate(const Tile &tile, const Values &field, const Values &schur, const Values &g,
                  const Values &x, const Values &rhs) {
        const auto &block = tile.block;
        Values ref(x.size()), product(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            ref[i] = field[block.nodes[i]];
            for (auto e : block.rows[i].upper) {
                if (e.first >= x.size()) continue;
                product[i] += e.second * x[e.first];
                if (e.first != i) product[e.first] += e.second * x[i];
            }
        }
        schurError = std::max(schurError, relative(schur, tile.schur));
        loadError = std::max(loadError, relative(g, tile.load));
        fieldError = std::max(fieldError, relative(x, ref));
        residual = std::max(residual, relative(product, rhs));
        if (schurError > 1.e-7 || loadError > 1.e-7 || fieldError > 1.e-7 || residual > 1.e-8) {
            std::cerr << schurError << " " << loadError << " " << fieldError << " " << residual << '\n';
            throw std::runtime_error("local replay disagreement");
        }
    }

    void write(std::ostream &out, const Step &s, const char *part) const {
        out << s.point << ',' << s.iteration << ',' << s.correction << ',' << part << ',' << count << ','
            << n << ',' << b << ',' << analyses << ',' << entries << ',' << forward << ',' << total << ','
            << conversion << ',' << setup << ',' << factor << ',' << load << ',' << panel << ',' << update
            << ',' << gram << ',' << recovery << ',' << schurError << ',' << loadError << ',' << fieldError
            << ',' << residual << '\n';
    }
};

struct Method {
    std::string name;
    std::size_t width;
    int order;
    bool simplicial;
};

const Method methods[] = {
    {"native32",32,-1,false}, {"native128",128,-1,false},
    {"amd32",32,CHOLMOD_AMD,false}, {"amd128",128,CHOLMOD_AMD,false},
    {"metis32",32,CHOLMOD_METIS,false}, {"amd-ldl32",32,CHOLMOD_AMD,true},
    {"amd-gram",0,CHOLMOD_AMD,true}, {"metis-gram",0,CHOLMOD_METIS,true},
    {"paired-gram",0,CHOLMOD_METIS,true}, {"paired-two-pass",0,CHOLMOD_METIS,true}
};

class Replay {
    Method method;
    NativeSymbolicCache cache;
    std::array<std::unique_ptr<NativeLocalCholesky>, 42> direct;
    std::array<std::unique_ptr<NativeLocalSchur>, 42> retained;
public:
    explicit Replay(const Method &m) : method(m) {}

    void run(unsigned id, const Tile &tile, const Values &field, Stats &stats,
             GramStudy mode = GramStudy::Off) {
        const auto &block = tile.block;
        const auto n = block.interior, b = tile.load.size();
        // The live solve also retains each domain's numerical factor for
        // recovery. Reuse only its symbolic analysis across Newton steps.
        NativeLocalTimings times;
        auto &solver = direct.at(id);
        if (id == 0)
            for (auto &previous : retained) previous.reset();
        auto &native = retained.at(id);
        Values schur, g;
        const auto start = Clock::now();
        if (method.order == -1) {
            native = std::make_unique<NativeLocalSchur>(id, block, method.width, false, &cache, &times);
            stats.factor += native->factorSeconds();
            stats.analyses += !native->symbolicHit();
            stats.entries += native->factorEntries();
        } else {
            if (!solver)
                solver = std::make_unique<NativeLocalCholesky>(method.order, method.simplicial);
            auto result = solver->condense(block, method.width, schur, g, times, nullptr, mode);
            if (method.name == "paired-gram" || method.name == "paired-two-pass")
                require(schur == tile.schur && g == tile.load, "Gram capture mismatch");
            stats.factor += result.factor;
            stats.analyses += result.analyses;
            stats.entries += result.factorEntries;
            stats.setup += result.setup;
        }
        stats.total += seconds(start);
        stats.n += n;
        stats.b += b;
        ++stats.count;
        stats.forward += times.forwardEntries;
        stats.load += times.load;
        stats.panel += times.panel;
        stats.update += times.update;
        stats.gram += times.gram;
        stats.conversion += times.conversion;
        if (native) {
            g = native->load();
            for (std::size_t j = 0; j < b; ++j)
                for (std::size_t i = 0; i <= j; ++i)
                    schur.push_back(native->coefficient(i,j));
            native->releaseTrace();
        }
        Values rhs(n);
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] = block.rows[i].rhs;
            for (auto entry : block.rows[i].upper)
                if (entry.first >= n)
                    rhs[i] -= entry.second * field[block.nodes[entry.first]];
        }
        const auto recovery = Clock::now();
        const auto x = native ? native->solveInterior(rhs) : solver->solve(rhs);
        stats.recovery += seconds(recovery);
        stats.validate(tile, field, schur, g, x, rhs);
    }
};

void selfTest() {
    // Kii = [4 -1; -1 3], Kib = [-2 0; 0 -1]. Both boundary
    // columns reach the second pivot. The trace principal block is global.
    NativeLocalBlock block{2, {2, 5, 0, 4}, {
        {2., {{0,4.},{1,-1.},{2,-2.}}}, {1., {{1,3.},{3,-1.}}}, {}, {}}};
    // Live Newton creates a separate numerical factor on each visit.
    // Keep the old factor alive while making and rejecting trial changes.
    std::shared_ptr<const Analysis> cache;
    NativeLocalCholesky first(CHOLMOD_AMD, true);
    NativeLocalTimings times;
    Values schur, g;
    require(first.condense(block, 0, schur, g, times, &cache).analyses == 1,
            "missing first analysis");
    // Recompute symbolic reach when Kib changes with Kii fixed. Include
    // a vanishing column and exact cancellation in the forward solve.
    for (auto mode : {GramStudy::Split, GramStudy::Reach, GramStudy::FusedReach, GramStudy::TwoPass}) {
        for (double extra : {0., .5, -.75}) {
            auto test = block;
            test.rows[1].upper = {{1,3.}, {2,extra}, {3,0.}};
            NativeLocalCholesky original(CHOLMOD_NATURAL, true), probe(CHOLMOD_NATURAL, true);
            NativeLocalTimings standard, measured;
            Values expected, received, load, rhs;
            original.condense(test, 0, expected, load, standard);
            probe.condense(test, 0, received, rhs, measured, nullptr, mode);
            require(expected == received && load == rhs, "changed Gram product or load");
            if (mode == GramStudy::TwoPass) {
                require(!measured.forwardEntries && !measured.visits && !measured.products &&
                        !measured.forward && !measured.product, "unexpected two-pass diagnostics");
                continue;
            }
            require(measured.forwardEntries == standard.forwardEntries, "changed Gram forward count");
            require(measured.visits == (mode == GramStudy::Split ? 4u : 3u) &&
                    measured.products == (mode == GramStudy::FusedReach ? 0u : extra == .5 ? 1u : 2u), "incorrect Gram work");
        }
    }
    // Noncontiguous support with multiple gaps and a second connected
    // component. Matching a dense scan also checks the root termination.
    NativeLocalBlock gaps;
    gaps.interior = 7;
    gaps.rows.resize(20);
    for (int i = 0; i < 20; ++i) gaps.nodes.push_back(i);
    for (int k = 0; k < 7; ++k) {
        auto &row = gaps.rows[k].upper;
        row.emplace_back(k, 8.);
        if (k < 5) row.emplace_back(k+1, -1.);
        if (k < 4) row.emplace_back(k+2, -.5);
        for (int j : {1,2,5,8,9,10})
            if (k == 0 || k == 6 || j % 2) row.emplace_back(7+j, k-j+.25);
    }
    NativeLocalCholesky reference(CHOLMOD_AMD, true);
    NativeLocalTimings normal;
    reference.condense(gaps, 0, schur, g, normal);
    for (auto mode : {GramStudy::Reach, GramStudy::Runs, GramStudy::Combined, GramStudy::FusedReach, GramStudy::TwoPass}) {
        NativeLocalCholesky probe(CHOLMOD_AMD, true);
        NativeLocalTimings measured;
        Values received, rhs;
        probe.condense(gaps, 0, received, rhs, measured, nullptr, mode);
        require(schur == received && rhs == g, "sparse Gram holes");
        if (mode == GramStudy::TwoPass) {
            require(!measured.forwardEntries && !measured.visits && !measured.products &&
                    !measured.forward && !measured.product, "two-pass holes with diagnostics");
            continue;
        }
        require(measured.forwardEntries == normal.forwardEntries, "sparse Gram count");
        if (mode == GramStudy::FusedReach)
            require(measured.visits >= measured.forwardEntries && measured.visits < 7*13 &&
                    !measured.products && !measured.forward && !measured.product, "fused reach work");
        else
            require(measured.products > measured.forwardEntries, "missing split products");
    }
    auto b2 = block;
    for (int step = 0; step < 3; ++step) {
        NativeLocalCholesky next(CHOLMOD_AMD, true);
        auto trial = cache;
        if (step == 0) b2.rows[0].upper[0].second += 2.;
        if (step == 1) b2.nodes[0] = 1;
        if (step == 2) {
            b2.nodes[0] = 2;
            b2.rows[0].upper.erase(b2.rows[0].upper.begin()+1);
        }
        NativeLocalTimings tick;
        const auto r = next.condense(b2, 0, schur, g, tick, &trial);
        require(r.analyses == (step != 0) && (trial == cache) == (step == 0),
                "wrong symbolic copy or invalidation");
        require(relative(first.solve({2., 5.}), {1., 2.}) < 1.e-12, "modified old factor");
    }
    for (auto width : {0u, 1u, 32u}) {
        NativeLocalCholesky solver(CHOLMOD_AMD, !width);
        auto b = block;
        for (int step = 0; step < 3; ++step) {
            if (step == 1) b.rows[0].upper.front().second += 1.;
            if (step == 2) b.nodes[0] = 1;
            NativeLocalTimings t;
            Values packed, load;
            auto r = solver.condense(b, width, packed, load, t);
            require(r.analyses == (step != 1), "incorrect symbolic reuse");
            const double a = step ? 5. : 4., d = 3.*a - 1.;
            require(relative(packed, {-12./d, -2./d, -a/d}) < 1.e-12 &&
                    relative(load, {14./d, (2.+a)/d}) < 1.e-12 &&
                    relative(solver.solve({a - 2., 5.}), {1.,2.}) < 1.e-12, "local solution mismatch");
        }
        b.rows[1].upper.front().second = -1.;
        NativeLocalTimings t;
        Values packed, load;
        try {
            solver.condense(b, width, packed, load, t);
            throw std::logic_error("accepted indefinite tile");
        } catch (const std::runtime_error &error) {
            require(std::string(error.what()) == "CHOLMOD factorization failed", "wrong pivot diagnostic");
        }
    }
}

// Exact arithmetic identity in the archived local numbering. Never use a
// signature or geometric similarity as proof of numerical equality.
struct Identity {
    using Entries = std::vector<std::tuple<std::size_t, std::size_t, double>>;
    Entries kii, kib;
    Values rhs;
    explicit Identity(const NativeLocalBlock &b) {
        for (std::size_t i = 0; i < b.interior; ++i) {
            rhs.push_back(b.rows[i].rhs);
            for (const auto &e : b.rows[i].upper)
                (e.first < b.interior ? kii : kib).emplace_back(i, e.first, e.second);
        }
    }
};

void reuseAudit(const char *path, const char *output) {
    std::ifstream in(path, std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    std::ofstream out(output);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << "point,step,correction,part,tiles,duplicate_kii,previous_kii,previous_operator,previous_rhs,previous_all\n";
    std::vector<Identity> previous;
    while (in.peek() != EOF) {
        const auto s = read(in);
        std::vector<Identity> current;
        for (const auto &tile : s.tiles) current.emplace_back(tile.block);
        for (unsigned start : {0u, 6u}) {
            const unsigned end = start ? 42 : 6;
            int duplicates = 0, factors = 0, operators = 0, loads = 0, all = 0;
            for (unsigned j = start; j < end; ++j) {
                const auto &item = current[j];
                for (unsigned k = 0; k < j; ++k)
                    if (item.kii == current[k].kii) {
                        ++duplicates;
                        break;
                    }
                if (previous.empty()) continue;
                const auto &last = previous[j];
                const bool factor = item.kii == last.kii;
                const bool op = factor && item.kib == last.kib;
                const bool load = item.rhs == last.rhs;
                factors += factor;
                operators += op;
                loads += load;
                all += op && load;
            }
            out << s.point << ',' << s.iteration << ',' << s.correction << ','
                << (start ? "stator" : "rotor") << ',' << end-start << ',' << duplicates << ','
                << factors << ',' << operators << ',' << loads << ',' << all << '\n';
        }
        previous = std::move(current);
    }
}

void replay(const char *name, const char *path, const char *output, bool screen) {
    const auto it = std::find_if(std::begin(methods), std::end(methods),
                                 [&](const Method &m) { return m.name == name; });
    require(it != std::end(methods), "unknown replay method");
    const bool twoPass = it->name == "paired-two-pass";
    const bool paired = twoPass || it->name == "paired-gram";
    require(!paired || !screen, "paired replay requires the full trajectory");
    Replay solver(*it);
    std::ifstream in(path, std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    std::ofstream out(output);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(12);
    if (paired)
        out << "point,step,correction,part,tiles,forward_entries,scan_s,split_reach_s,"
            << (twoPass ? "two_pass_s" : "fused_reach_s") << '\n';
    else
        out << "point,step,correction,part,tiles,private_rows,boundary_rows,analyses,factor_entries,"
           "forward_entries,total_s,conversion_s,analysis_s,factor_s,load_s,panel_s,update_s,gram_s,"
           "recovery_s,schur_error,load_error,field_error,residual\n";
    unsigned point = 0, step = 0, rotation = 0;
    while (in.peek() != EOF) {
        auto s = read(in);
        require(s.point == point && s.iteration == step, "incorrect trajectory");
        if (s.correction) { ++point; step = 0; }
        else ++step;
        if (screen && s.point != 0 && s.point != 3) continue;
        if (screen && s.iteration && !s.correction) continue;
        if (paired) {
            // Run all methods on each identical block before advancing.
            // Six rotor and 36 stator tiles balance all visit orders
            // separately on each step. Rotate each tile's order over time.
            constexpr int orders[][3] = {{0,1,2},{2,1,0},{1,0,2},{2,0,1},{0,2,1},{1,2,0}};
            const GramStudy modes[] = {GramStudy::Off, GramStudy::Reach,
                                       twoPass ? GramStudy::TwoPass : GramStudy::FusedReach};
            Stats results[2][3];
            for (unsigned id = 0; id < s.tiles.size(); ++id)
                for (int m : orders[(rotation+id)%6])
                    solver.run(id, s.tiles[id], s.field, results[id >= 6][m], modes[m]);
            ++rotation;
            for (unsigned part = 0; part < 2; ++part) {
                const auto &r = results[part];
                require(r[0].forward == r[1].forward && r[2].forward == (twoPass ? 0 : r[0].forward),
                        "Gram forward count changed");
                out << s.point << ',' << s.iteration << ',' << s.correction << ','
                    << (part ? "stator" : "rotor") << ',' << r[0].count << ',' << r[0].forward
                    << ',' << r[0].gram << ',' << r[1].gram << ',' << r[2].gram << '\n';
            }
            continue;
        }
        Stats rotor, stator;
        for (unsigned id = 0; id < s.tiles.size(); ++id)
            solver.run(id, s.tiles[id], s.field, id < 6 ? rotor : stator);
        rotor.write(out, s, "rotor");
        stator.write(out, s, "stator");
        out.flush();
        if (screen && point == 4) break;
    }
    require(!step && (screen ? point == 4 : point == 6 || point == 9), "truncated Newton sweep");
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--self-test") {
            selfTest();
            return 0;
        }
        if (argc == 4 && std::string(argv[1]) == "--reuse") {
            reuseAudit(argv[2], argv[3]);
            return 0;
        }
        const bool screen = argc == 5 && std::string(argv[4]) == "--screen";
        require(argc == 4 || screen, "usage: native_local_replay method archive output.csv [--screen]");
        replay(argv[1], argv[2], argv[3], screen);
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << "Local replay failed: " << ex.what() << '\n';
        return 1;
    }
}
