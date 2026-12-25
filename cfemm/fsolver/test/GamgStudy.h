#pragma once
#include <string>
namespace femm { namespace mesh { class LogicalMeshView; } }

namespace gamg {
bool isolate();
void begin(const femm::mesh::LogicalMeshView &, bool global, int pose, const std::string &capture, bool timing);
void beginSeriesPoint(int pose, bool enable);
int testGuard();
int replay(int argc, char **argv);
}
