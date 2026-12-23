// Read-only diagnostic for the in-memory Tangle record path. No welding,
// seam projection, solving or cache reuse is needed to observe the error.
#include "TangleMesherBackend.h"
#include "TiledModelJson.h"
#include "TiledModelMesher.h"
#include <tangle_mesh.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using XY = std::pair<double, double>;

double sixDigits(double x)
{
    std::stringstream stream;
    stream.imbue(std::locale::classic());
    stream << std::setprecision(6) << x;
    double rounded;
    if (!(stream >> rounded))
        throw std::runtime_error("cannot reproduce six-digit conversion");
    return rounded;
}

struct Samples {
    double maxMove = 0., maxRoundedError = 0.;
};

int probe(const char *file, double size, bool strict)
{
    using namespace femm;
    std::ifstream input(file);
    std::ostringstream json;
    json << input.rdbuf();
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> diagnostics;
    if (!tiled::loadTiledModelJson(json.str(), model, diagnostics) || model.lengthUnits != LengthMeters)
        throw std::runtime_error("expected a tiled model in metres");
    const auto geometry = tiled::validateTiledModel(model);
    if (!geometry.succeeded())
        throw std::runtime_error("invalid tile geometry");

    std::vector<Samples> samples;
    fmesher::TangleMesherBackend backend({}, [&](const ::FemProblem &records,
                                                const ::MeshOptions &options, ::Mesh &raw) {
        const auto &source = model.tiles.at(samples.size()).geometry.nodes;
        if (source.size() != records.nodes.size())
            throw std::runtime_error("input vertex count changed");
        const int status = tangle_mesh_fem(records, options, raw);
        if (status != TANGLE_OK) return status;
        Samples sample;
        for (std::size_t i = 0; i < source.size(); ++i) {
            const XY point{records.nodes[i].x, records.nodes[i].y};
            if (point != XY{source[i].x, source[i].y})
                throw std::runtime_error("coordinate changed before Tangle");
            const XY rounded{sixDigits(point.first), sixDigits(point.second)};
            // Tangle reorders vertices, so input indices cannot be used
            // as output indices. This scan is outside the meshing timer.
            double nearest = std::numeric_limits<double>::infinity();
            double nearestRounded = nearest;
            for (const auto &v : raw.vertices) {
                nearest = std::min(nearest, std::hypot(v.x-point.first, v.y-point.second));
                nearestRounded = std::min(nearestRounded, std::hypot(v.x-rounded.first, v.y-rounded.second));
            }
            sample.maxRoundedError = std::max(sample.maxRoundedError, nearestRounded);
            sample.maxMove = std::max(sample.maxMove, nearest);
        }
        samples.push_back(sample);
        return status;
    });
    mesh::MeshingOptions options;
    options.defaultElementSize = size;
    options.forceMaximumElementArea = size > 0.;
    const auto result = fmesher::meshTiledModel(model, backend, options);
    if (!result.ok)
        throw std::runtime_error(result.diagnostics.empty() ? "meshing failed" :
                                 result.diagnostics.front().message);
    bool passed = true;
    for (std::size_t i = 0; i < model.tiles.size(); ++i) {
        const auto &tile = model.tiles[i];
        const auto &sample = samples.at(i);
        const auto &t = result.instanced.templates.at(i);
        const auto &lead = t.seams.at(0).orderedNodes;
        const auto &trail = t.seams.at(1).orderedNodes;
        if (lead.empty() || trail.size() != lead.size())
            throw std::runtime_error("invalid matched seam");
        const auto step = mesh::RigidTransform2D::rotationAbout(
            tile.repeat.centerXMetres, tile.repeat.centerYMetres, geometry.tiles.at(i).pitchDegrees);
        double gap = 0.;
        for (std::size_t j = 0; j < lead.size(); ++j) {
            const auto &a = t.localMesh.nodes.at(lead[j]);
            const auto &b = t.localMesh.nodes.at(trail[j]);
            double x, y;
            step.applyPoint(a.x, a.y, x, y);
            const double error = std::hypot(x-b.x, y-b.y);
            if (!std::isfinite(error)) throw std::runtime_error("nonfinite seam error");
            gap = std::max(gap, error);
        }
        const auto count = tile.geometry.nodes.size();
        std::cout << std::setprecision(17) << "tile=" << i << " input=" << count
                  << " six_error_m=" << sample.maxRoundedError
                  << " max_move_m=" << sample.maxMove << " seam_pairs=" << lead.size()
                  << " max_gap_m=" << gap << " nodes=" << t.localMesh.nodes.size()
                  << " triangles=" << t.localMesh.elements.size() << '\n';
        // Strict mode is a migration check for round-trip builds. Allow
        // floating-point noise from the mesher's internal transformations.
        const double limit = strict ? 1.e-12 : mesh::InstancedMeshWeldToleranceMetres;
        if (sample.maxMove > limit || gap > limit)
            passed = false;
    }
    return passed ? 0 : 1;
}
} // namespace

int main(int argc, char **argv)
{
    try {
        if (argc < 3 || argc > 4 || (argc == 4 && std::string(argv[3]) != "--strict"))
            throw std::invalid_argument("usage: tiled_seam_probe MODEL.json SIZE_METRES [--strict]");
        std::size_t end = 0;
        const double size = std::stod(argv[2], &end);
        if (argv[2][end] || !std::isfinite(size) || size < 0.)
            throw std::invalid_argument("expected nonnegative size (0 for default)");
        return probe(argv[1], size, argc == 4);
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
