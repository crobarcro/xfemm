#ifndef XFEMM_TEMPLATE_CACHE_H
#define XFEMM_TEMPLATE_CACHE_H

#include "TiledModelMesher.h"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace fmesher {
namespace detail {

#define XFEMM_STRINGIFY_IMPL(x) #x
#define XFEMM_STRINGIFY(x) XFEMM_STRINGIFY_IMPL(x)
constexpr char tangleWriterId[] = XFEMM_STRINGIFY(XFEMM_TANGLE_WRITER_ID);
#undef XFEMM_STRINGIFY
#undef XFEMM_STRINGIFY_IMPL

// The recipe controls the layout and physics on every load. Compare only
// inputs that can affect meshing, raw marker numbering or seam extraction.
inline std::string templateKey(const femm::tiled::TiledModel &model,
                               const femm::mesh::MeshingOptions &options,
                               const char *backend)
{
    std::ostringstream key;
    key.imbue(std::locale::classic());
    if (std::strcmp(backend, "Tangle") == 0)
        key << tangleWriterId << ' ';
    key << std::setprecision(std::numeric_limits<double>::max_digits10)
        << backend << ' ' << int(model.lengthUnits) << ' ' << model.minAngle << ' '
        << model.precision << ' ' << options.minimumAngleDegrees << ' '
        << options.defaultElementSize << ' ' << options.forceMaximumElementArea
        << options.suppressExteriorSteinerPoints << options.suppressUnusedVertices
        << ' ' << model.pointProps.size() << '\n';
    for (const auto &b : model.boundaryProps)
        key << "B " << std::quoted(b->BdryName) << ' ' << b->BdryFormat << '\n';
    for (const auto &tile : model.tiles) {
        key << "T " << std::quoted(tile.name) << ' ' << std::quoted(tile.seamBoundary)
            << ' ' << std::quoted(tile.airGapBoundary) << ' ' << tile.repeat.centerXMetres
            << ' ' << tile.repeat.centerYMetres << '\n';
        for (const auto &n : tile.geometry.nodes)
            key << "N " << n.x << ' ' << n.y << ' ' << n.boundaryMarker << '\n';
        for (const auto &s : tile.geometry.segments)
            key << "S " << s.n0 << ' ' << s.n1 << ' ' << s.maxSideLength << ' '
                << s.boundary << ' ' << s.hidden << '\n';
        for (const auto &a : tile.geometry.arcs)
            key << "A " << a.n0 << ' ' << a.n1 << ' ' << a.arcLength << ' '
                << a.maxSegDegrees << ' ' << a.boundary << ' ' << a.hidden << '\n';
        for (const auto &l : tile.geometry.labels)
            key << "L " << l.x << ' ' << l.y << ' ' << l.hole << ' ' << l.maxArea << '\n';
    }
    return key.str();
}

// Version 1 uses little-endian integers and binary64 coordinates. Decode
// one complete record before growing any collection. Never resize from
// untrusted counts. This is a local cache, not an authenticated archive.
class TemplateCache {
    std::ifstream input;
    std::string output;
    std::uint64_t checksum = 14695981039346656037ULL;

    void bytes(char *data, std::size_t size)
    {
        if (reading()) {
            if (!input.read(data, size))
                throw std::runtime_error("truncated template cache");
        } else {
            output.append(data, size);
        }
        for (std::size_t i = 0; i < size; ++i)
            checksum = (checksum ^ static_cast<unsigned char>(data[i])) * 1099511628211ULL;
    }

    std::uint64_t number(std::uint64_t value = 0, int width = 4)
    {
        if (width == 4 && value > UINT32_MAX)
            throw std::runtime_error("template cache v1 index overflow");
        char data[8];
        for (int i = 0; i < width; ++i)
            data[i] = static_cast<char>(value >> (8 * i));
        bytes(data, width);
        value = 0;
        for (int i = width - 1; i >= 0; --i)
            value = (value << 8) | static_cast<unsigned char>(data[i]);
        return value;
    }

    double coordinate(double value = 0.)
    {
        static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
                      "template cache requires binary64");
        std::uint64_t bits;
        std::memcpy(&bits, &value, 8);
        bits = number(bits, 8);
        std::memcpy(&value, &bits, 8);
        return value;
    }

    std::int32_t marker(std::int32_t value = 0)
    {
        const auto raw = number(static_cast<std::uint32_t>(value));
        return raw <= INT32_MAX ? static_cast<std::int32_t>(raw)
                                : -1 - static_cast<std::int32_t>(UINT32_MAX - raw);
    }

public:
    bool reading() const { return input.is_open(); }

    void open(const std::string &path, const std::string &key)
    {
        input.open(path, std::ios::binary);
        std::string header = "XFEMM-TEMPLATE 2\n";
        auto expected = header;
        bytes(&header[0], header.size());
        if (header != expected)
            throw std::runtime_error("unsupported template cache version, choose a new cache path");
        auto actual = key;
        if (number(key.size()) != key.size())
            throw std::runtime_error("template cache inputs changed");
        bytes(&actual[0], actual.size());
        if (actual != key)
            throw std::runtime_error("template cache inputs changed");
    }

    void write(const femm::mesh::SolverMesh &mesh, const femm::mesh::MeshBoundaryMatch &match)
    {
        number(mesh.nodes.size());
        for (const auto &n : mesh.nodes) {
            coordinate(n.x);
            coordinate(n.y);
            marker(n.boundaryMarker);
        }
        number(mesh.elements.size());
        for (const auto &e : mesh.elements) {
            for (auto n : e.nodes)
                number(n);
            marker(e.regionAttribute);
        }
        number(mesh.edges.size());
        for (const auto &e : mesh.edges) {
            number(e.first);
            number(e.second);
            marker(e.boundaryMarker);
        }
        number(match.firstNodes.size());
        for (auto n : match.firstNodes)
            number(n);
        for (auto n : match.secondNodes)
            number(n);
    }

    femm::mesh::MeshResult read(std::size_t seam, std::size_t regions)
    {
        femm::mesh::MeshResult result;
        auto &mesh = result.mesh;
        for (auto count = number(); count; --count)
            mesh.nodes.push_back({coordinate(), coordinate(), marker()});
        for (auto count = number(); count; --count) {
            femm::mesh::SolverMesh::Element e;
            for (auto &n : e.nodes)
                n = number();
            e.regionAttribute = marker();
            if (e.regionAttribute < 1 || static_cast<std::size_t>(e.regionAttribute) > regions)
                throw std::runtime_error("invalid cached template region");
            mesh.elements.push_back(e);
        }
        for (auto count = number(); count; --count)
            mesh.edges.push_back({number(), number(), marker()});
        result.boundaryMatches.emplace_back();
        auto &match = result.boundaryMatches.front();
        match.boundaryProperty = seam;
        const auto size = number();
        for (auto *chain : {&match.firstNodes, &match.secondNodes}) {
            for (std::size_t i = 0; i < size; ++i) {
                const auto n = number();
                if (n >= mesh.nodes.size())
                    throw std::runtime_error("invalid cached seam node");
                chain->push_back(n);
            }
        }
        result.status = femm::mesh::MeshStatus::Success;
        return result;
    }

    void finish(const std::string &path)
    {
        const auto expected = checksum;
        if (number(expected, 8) != expected || (reading() && input.peek() != EOF))
            throw std::runtime_error("template cache checksum or length mismatch");
        if (reading())
            return;
        // Exclusive creation also protects an existing but unreadable file.
        auto *file = std::fopen(path.c_str(), "wbx");
        if (!file)
            throw std::runtime_error("cannot create template cache " + path);
        const auto written = std::fwrite(output.data(), 1, output.size(), file);
        if (std::fclose(file) != 0 || written != output.size()) {
            std::remove(path.c_str());
            throw std::runtime_error("could not finish template cache");
        }
    }
};

} // namespace detail
} // namespace fmesher
#endif
