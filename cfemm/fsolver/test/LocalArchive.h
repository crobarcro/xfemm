#ifndef XFEMM_TEST_LOCAL_ARCHIVE_H
#define XFEMM_TEST_LOCAL_ARCHIVE_H

#include "FSolverAnalysisBackend.h"

#include <cstdint>
#include <fstream>
#include <limits>

namespace xfemm_test {

// Trusted, native-endian benchmark records. Write each local contribution
// before the solver releases it, then the full recovered field or increment.
// No archived data is used to advance Newton.
class LocalArchive {
    std::ofstream out;
    std::uint32_t count = 0;

    template<typename T> void write(const T &v) {
        out.write(reinterpret_cast<const char *>(&v), sizeof(v));
    }

    void index(std::size_t value) {
        if (value > std::numeric_limits<std::uint32_t>::max())
            throw std::length_error("local archive index overflow");
        write(static_cast<std::uint32_t>(value));
    }

    void block(std::size_t domain, const femm::NativeLocalBlock &b, const femm::NativeLocalSchur &s) {
        index(Block);
        index(domain);
        index(b.interior);
        index(b.rows.size() - b.interior);
        for (std::size_t i = 0; i < b.rows.size(); ++i) {
            const auto &row = b.rows[i];
            index(b.nodes[i]);
            write(row.rhs);
            index(row.upper.size());
            for (const auto &entry : row.upper) {
                index(entry.first);
                write(entry.second);
            }
        }
        for (std::size_t j = 0; j < s.load().size(); ++j) {
            write(s.load()[j]);
            for (std::size_t i = 0; i <= j; ++i)
                write(s.coefficient(i,j));
        }
        ++count;
    }

    void finish(const femm::NativeTraceSample &s) {
        if (!count || count != s.result.reuse.factorBuilds || s.result.direct.factors != 1)
            throw std::runtime_error("incomplete direct Newton step");
        index(Step);
        index(point);
        index(s.iteration);
        index(s.correction);
        index(count);
        index(s.field.size());
        index(s.result.fullRows.size());
        for (int i : s.result.fullRows)
            index(i);
        for (double x : s.field)
            write(x);
        count = 0;
        out.flush();
    }

public:
    enum : std::uint32_t { Block = 0x58464231, Step = 0x58465331 };
    std::size_t point = 0;

    void install(femm::FSolverAnalysisBackend &backend, const std::string &path) {
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(path + ".local", std::ios::binary);
        backend.setNativeNewtonTraceObserver(
            [this](const auto &s) { finish(s); },
            [this](auto domain, const auto &b, const auto &s) { block(domain, b, s); });
    }
};

} // namespace xfemm_test
#endif
