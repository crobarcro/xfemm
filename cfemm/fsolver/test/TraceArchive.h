#ifndef XFEMM_TEST_TRACE_ARCHIVE_H
#define XFEMM_TEST_TRACE_ARCHIVE_H

#include "fsolver.h"

#include <cstdint>
#include <ostream>
#include <stdexcept>

namespace xfemm_test {

// Local benchmark interchange only. Upper CSR is also lower CSC for
// the symmetric system. Keep stored zeros and the exact solver order.
inline void writeTrace(std::ostream &out, int pose, const femm::NativeTraceSample &s)
{
    static_assert(sizeof(int) == 4 && sizeof(double) == 8, "unexpected trace format");
    const auto n = s.rhs.size();
    if (!n || n != s.result.fullRows.size() || n != s.result.values.size() ||
        n > 100000 || s.upper.size() > 10000000)
        throw std::runtime_error("invalid trace dimensions");
    std::vector<int> offsets(n + 1), columns;
    std::vector<double> values;
    columns.reserve(s.upper.size());
    values.reserve(s.upper.size());
    int row = -1, col = -1;
    for (auto e : s.upper) {
        if (e.row < 0 || e.column < e.row || e.column >= static_cast<int>(n) ||
            e.row < row || (e.row == row && e.column <= col))
            throw std::runtime_error("unordered trace triangle");
        row = e.row;
        col = e.column;
        ++offsets[row + 1];
        columns.push_back(col);
        values.push_back(e.value);
    }
    for (std::size_t i = 1; i <= n; ++i)
        offsets[i] += offsets[i - 1];
    const int header[] = {0x58465431, pose, s.iteration, s.correction, static_cast<int>(n),
                          offsets.back(), s.result.iterations};
    out.write(reinterpret_cast<const char *>(header), sizeof(header));
    out.write(reinterpret_cast<const char *>(&s.precision), sizeof(double));
    const auto write = [&](const auto &v) {
        out.write(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(v[0]));
    };
    write(s.result.fullRows);
    write(offsets);
    write(columns);
    write(values);
    write(s.rhs);
    write(s.result.values);
}

} // namespace xfemm_test
#endif
