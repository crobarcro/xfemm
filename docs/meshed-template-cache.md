# Reusing meshed tiles across processes

Pass a second filename when opening a tiled model in MATLAB or Octave.
Rebuild the session MEX after upgrading.

```matlab
s = xfemm.femmsession('machine.json', 'machine.xfmt');
s.setCircuit('phase', 'current', 2);
s.solve();
delete(s);
t = xfemm.femmsession('machine.json', 'machine.xfmt');
```

C++ callers can use `fmesher::meshTiledModelCached(model, backend, path, options)`.
Check `ok` before using the result. A successful read sets `templatesLoaded`.
A missing file is created exclusively after successful tiling. An existing
file must match. Choose a new path after changing geometry, boundary
numbering, mesh controls or mesher implementation. Use a separate path for
each writer. A stale, partial or corrupt file yields an error and is left
in place. Calls without a cache path retain the original behaviour.

The cache contains one mesh per tile in recipe order. Change the repeat
count, closure, currents, material properties or overrides in the JSON
and reuse the same file. The new layout must still pass tiling validation.
A new session rebuilds labels, transforms, seam welds, periodic constraints
and air-gap couplings. The cache contains no fields or accepted state.
Use local files from trusted sources. The checksum detects accidental
damage and does not authenticate data.

## Version 2

**Use a new path for version 2 and rebuild the session MEX.** Version 1
files may contain rounded geometry even when every model parameter
matches. They are rejected before reading the mesh and left in place.
The [seam precision experiment](benchmarks/seam-precision.md) shows how
loading a version 1 file could mask a change of triangulation.

An ASCII `XFEMM-TEMPLATE 2` line ending in LF precedes a little-endian
uint32 byte count and that many bytes of the canonical input key in
`TemplateCache.h`. The key includes the backend name, units, meshing
parameters, boundary definitions, centres, seams and geometry. For Tangle
it starts with the Git blob ID of the actual `tangle.cpp` bytes and a
space. CMake tracks edits to that source, including local overrides.
CMake without Git uses SHA-256 and hence a separate cache namespace.
Even a comment or line-ending change can cause a conservative miss.
This check covers the record writer. It does not identify headers, other
source files or compiler settings. Still regenerate on other mesher changes.

All integers are little endian. Each tile has four uint32 counts, each immediately followed by its records.

1. Nodes contain two binary64 coordinates in metres and an int32 raw marker.
2. Triangles contain three uint32 node indices and an int32 region attribute.
3. Edges contain two uint32 node indices and an int32 raw marker.
4. The matched seam length precedes two arrays of that length containing
   uint32 node indices, first chain then second chain.

Indices are zero-based. Region attributes are one-based. A uint64 FNV-1a
checksum covers all preceding bytes. Extra bytes and unknown versions fail.

## H3 benchmark

Run the following twice from the repository root with a new cache path.

```sh
cfemm/bin/instanced_solver_benchmark --method native --instance-divisor 6 \
    --template-cache machine.xfmt
```

With the original version 1 writer on the 60° radial machine, a Tangle Release run took 40.6 ms
to mesh and write and 11.9 ms to reload and validate. The file was 856 KiB.
A fresh uncached solve and both cache runs produced 40,329 nodes, 79,750
elements and the same rounded field checksum. The `native_h3_template_cache`
CTest compares fresh and reloaded native fields after changing sector size
and signed turns, checks topology identities, and exercises rejection paths.

Python sessions accept the same path with `FemmSession("machine.json", template_cache="machine.xfmt")`.
