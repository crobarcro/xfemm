// Standalone comparison on the same already-constrained interface equations.
// Shares the numerical path with the optional live interface solver.
#include "linsolve/backend_factory.h"
#include "../NativeTraceCholesky.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <numeric>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace femm::trace;

struct Equation {
    int position, step, correction, iterations;
    double tolerance;
    Pattern pattern;
    Values a, rhs, reference;
    int size() const { return static_cast<int>(rhs.size()); }

    void validate() const {
        const auto &p = pattern.offsets;
        const auto &j = pattern.columns;
        require(p.front() == 0 && p.back() == static_cast<int>(a.size()), "bad trace offsets");
        for (int i = 0; i < size(); ++i) {
            require(p[i] < p[i+1] && p[i+1] <= p.back() && j[p[i]] == i, "missing diagonal");
            for (int k = p[i]; k < p[i+1]; ++k)
                require(j[k] < size() && (k == p[i] || j[k-1] < j[k]) && std::isfinite(a[k]),
                        "invalid upper triangle");
            require(std::isfinite(rhs[i]) && std::isfinite(reference[i]), "non-finite vector");
        }
    }

    // Same local format as TraceArchive.h. No disk I/O enters the solve clock.
    void read(std::istream &input) {
        static_assert(sizeof(int) == 4 && sizeof(double) == 8, "unexpected trace format");
        int h[7];
        input.read(reinterpret_cast<char *>(h), sizeof(h));
        input.read(reinterpret_cast<char *>(&tolerance), sizeof(tolerance));
        const int n = h[4], nz = h[5];
        require(h[0] == 0x58465431 && h[1] >= 0 && h[2] >= 0 && (h[3] == 0 || h[3] == 1) &&
                n > 0 && n <= 100000 && nz >= n && nz <= 10000000 && h[6] > 0 &&
                tolerance > 0 && tolerance <= 1.e-14, "bad trace header");
        position = h[1]; step = h[2]; correction = h[3]; iterations = h[6];
        const auto take = [&](auto &v, int count) {
            v.resize(count);
            input.read(reinterpret_cast<char *>(v.data()), count * sizeof(v[0]));
        };
        take(pattern.rows, n);
        take(pattern.offsets, n+1);
        take(pattern.columns, nz);
        take(a, nz);
        take(rhs, n);
        take(reference, n);
        validate();
    }

    double residual(const Values &x) const {
        Values r = rhs;
        double r2 = 0., b2 = 0.;
        for (int i = 0; i < size(); ++i) {
            for (int k = pattern.offsets[i]; k < pattern.offsets[i+1]; ++k) {
                const int j = pattern.columns[k];
                r[i] -= a[k] * x[j];
                if (i != j) r[j] -= a[k] * x[i];
            }
            r2 += r[i]*r[i];
            b2 += rhs[i]*rhs[i];
        }
        require(std::isfinite(b2) && b2 > 0., "expected nonzero load");
        return std::sqrt(r2/b2);
    }
};

// Compare the actual xfemm backends, including their matrix insertion costs.
// The packed solve alone is also timed, matching the existing trace clock.
Result iterative(const Equation &q, bool packed)
{
    Result result;
    const auto start = Clock::now();
    {
        using namespace femm;
        auto system = create_backend<double>(packed ? BackendKind::Legacy : BackendKind::Petsc);
        require(bool(system), "requested backend unavailable");
        std::vector<int> sizes(q.size());
        for (int i = 0; i < q.size(); ++i) {
            for (int k = q.pattern.offsets[i]; k < q.pattern.offsets[i+1]; ++k) {
                ++sizes[i];
                if (q.pattern.columns[k] != i) ++sizes[q.pattern.columns[k]];
            }
        }
        require(system->createWithRowSizes(sizes), "backend setup failed");
        system->set_precision(q.tolerance);
        for (int i = 0; i < q.size(); ++i) {
            system->rhs()[i] = q.rhs[i];
            for (int k = q.pattern.offsets[i+1]; k-- > q.pattern.offsets[i];)
                system->put(q.a[k], i, q.pattern.columns[k]);
        }
        result.setup = seconds(start);
        const auto solve = Clock::now();
        const auto report = system->solve({});
        result.solve = seconds(solve);
        require(report.converged, "iterative replay did not converge");
        result.iterations = report.iterations;
        const auto &x = system->solution();
        result.x.assign(x.begin(), x.end());
    }
    result.total = seconds(start);
    return result;
}

struct Errors {
    double residual, scaled = 0., relative = 0.;
};

Errors check(const Equation &q, const Result &r, bool packed)
{
    Errors errors{q.residual(r.x)};
    double diff = 0., norm = 0.;
    for (int i = 0; i < q.size(); ++i) {
        const double delta = std::abs(r.x[i] - q.reference[i]);
        errors.scaled = std::max(errors.scaled, delta / (1. + std::abs(q.reference[i])));
        diff += delta * delta;
        norm += q.reference[i] * q.reference[i];
    }
    // A tiny final correction must agree relative to its own magnitude.
    errors.relative = std::sqrt(diff / norm);
    require(errors.residual <= 1.e-5 && errors.scaled <= 1.e-7 && errors.relative <= 1.e-7,
            "trace residual or reference agreement failed");
    if (packed)
        require(r.iterations == q.iterations &&
                std::memcmp(r.x.data(), q.reference.data(), r.x.size()*sizeof(double)) == 0,
                "packed replay changed the Newton trajectory");
    return errors;
}

void selfTest()
{
    Equation q{0, 0, 0, 0, 1.e-14, {{3, 8, 11}, {0, 2, 4, 5}, {0, 1, 1, 2, 2}},
               {4., -1., 4., -1., 4.}, {2., 4., 10.}, {1., 2., 3.}};
    Direct solver(CHOLMOD_AMD, true, false);
    const auto run = [&](int builds) {
        q.validate();
        const auto r = solver.solve(q.pattern, q.a, q.rhs.data());
        require(r.analyses == builds, "symbolic invalidation failed");
        check(q, r, false);
    };
    run(1);
    q.a[0] = 6.;
    q.rhs[0] = 4.;
    run(0);
    q.pattern.rows[0] = 2;
    run(1);
    q.pattern.columns[1] = 2; // same size and nnz, different edge
    q.rhs = {3., 5., 9.};
    run(1);
    q.pattern.columns[1] = 3;
    try { q.validate(); }
    catch (const std::runtime_error &) { return; }
    throw std::runtime_error("invalid column accepted");
}

void replay(const std::string &name, const std::string &inputPath, const std::string &outputPath)
{
    const bool packed = name == "packed";
    std::unique_ptr<Direct> direct;
    if (packed) {
        const auto *storage = std::getenv("XFEMM_LEGACY_PCG_STORAGE");
        require(storage && std::string(storage) == "packed", "select packed storage explicitly");
    } else if (name != "petsc") {
        require(name == "natural" || name == "amd" || name == "amd-fresh" ||
                name == "metis" || name == "amd-ldl", "unknown method");
        const int ordering = name == "natural" ? CHOLMOD_NATURAL :
                             name == "metis" ? CHOLMOD_METIS : CHOLMOD_AMD;
        direct = std::make_unique<Direct>(ordering, name != "amd-fresh", name == "amd-ldl");
    }
    std::ifstream input(inputPath, std::ios::binary);
    input.exceptions(std::ios::badbit | std::ios::failbit);
    std::ofstream out(outputPath);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17)
        << "pose,step,correction,rows,upper,reference_its,iterations,analyses,factor_entries,factor_slots,"
           "setup_s,factor_s,solve_s,total_s,reference_residual,residual,max_scaled,relative_l2\n";
    Equation q{};
    int count = 0;
    while (input.peek() != EOF) {
        q.read(input);
        const double referenceResidual = q.residual(q.reference);
        require(referenceResidual <= 1.e-5, "invalid control residual");
        const Result r = direct ? direct->solve(q.pattern, q.a, q.rhs.data()) : iterative(q, packed);
        const auto errors = check(q, r, packed);
        out << q.position << ',' << q.step << ',' << q.correction << ',' << q.size() << ','
            << q.a.size() << ',' << q.iterations << ',' << r.iterations << ',' << r.analyses << ','
            << r.factorEntries << ',' << r.factorSlots << ',' << r.setup << ',' << r.factor << ','
            << r.solve << ',' << r.total << ',' << referenceResidual << ',' << errors.residual << ','
            << errors.scaled << ',' << errors.relative << std::endl;
        ++count;
    }
    require(count > 0, "incomplete trace");
}
} // namespace

int main(int argc, char **argv)
{
    try {
        if (argc == 2 && std::string(argv[1]) == "--self-test")
            selfTest();
        else {
            require(argc == 4, "usage: native_trace_replay method archive output.csv");
            replay(argv[1], argv[2], argv[3]);
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "Trace replay failed: " << e.what() << '\n';
        return 1;
    }
}
