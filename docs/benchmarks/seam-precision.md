# Why the tiled seams differ

This investigation uses the former six-digit pin. The
[follow-up validation and upgrade](tangle-roundtrip.md) covers the
merged fix, independent redraws, mesh refinement and cache migration.

**The in-memory Tangle reader rounds the input before triangulation.**
Preserving double precision removed the measured seam mismatch on
both machine meshes. The text conversion took about 0.41 ms for the two
templates combined. Fixing precision has a stronger case than rewriting
this path for speed.

[Template measurements](seam-geometry.csv) · [120 timing samples](seam-bridge.csv) ·
[48 operating points](seam-precision.csv) · [Reproduction](#reproduction)

## Locating the error

The pinned [Tangle record entry point](https://github.com/crobarcro/tangle/blob/b5d51ad8639526a83576b42aee5ce1ef82d96e9b/tangle.cpp#L5563-L5614)
writes a FEMM document into an `ostringstream`, constructs an
`istringstream` from it and calls the ordinary reader. There is no
file I/O. The output stream defaults to six significant digits.
Independently rounded x and y values generally break the rotation
relating two cuts. A file supplied directly to the path-based API
does not go through this writer.

The [probe](../../cfemm/fmesher/test/tiled_seam_probe.cpp) checks that
all 150 parsed drawing points arrive unchanged at the Tangle API. It
then locates the nearest raw output vertex to each input point and to
its six-digit prediction. The largest distance to the **rounded**
prediction was 2.46e−18 m or less in the pinned build. The mismatch
already exists before xfemm converts or welds the mesh. Finally the
probe rotates every leading seam point by one pitch and compares it
with the corresponding trailing point, including all generated splits.

The isolated experiment changes **one stream setting**, immediately
before `writeFemStream(problem, buffer)` in Tangle.

```cpp
buffer.precision(std::numeric_limits<double>::max_digits10);
```

| Template | Source points | Largest input move, pinned | Worst seam gap, pinned | Worst seam gap, round-trip |
|---|---:|---:|---:|---:|
| Rotor | 23 | 66.3 nm | 56.4 nm | 7.76e−18 m |
| Stator | 127 | 450.5 nm | 317.3 nm | 2.80e−17 m |

Both densities gave the same maxima. The largest input move with the
new setting was 1.94e−18 m. In an additional geometry-only test, shifting
all x coordinates, labels and centres by 0.5 m caused the pinned
mesher to report no usable rotor seam pair at both densities. With
round-trip precision both meshes succeeded, with a worst gap below
2.24e−16 m. The translation test involves no magnetic solve. It
does not assert translation-invariant triangulation.

## How much time goes through text?

Each sample sums the rotor and stator times from one process. We
alternated build order over 30 pairs per resolution, with no competing
study jobs. The entries are medians in milliseconds. The last column
is the median of each run's percentage. Medians need not add.

| Templates | Stream | Format | Copy and open | Parse records | Combined | Tangle total | Share |
|---|---|---:|---:|---:|---:|---:|---:|
| Coarse | Pinned | 0.210 | 0.004 | 0.180 | 0.409 | 21.80 | 1.96% |
| Coarse | Round-trip | 0.272 | 0.004 | 0.206 | 0.519 | 21.50 | 2.37% |
| Dense | Pinned | 0.211 | 0.004 | 0.175 | 0.411 | 35.68 | 1.12% |
| Dense | Round-trip | 0.255 | 0.004 | 0.214 | 0.468 | 36.54 | 1.32% |

The timer runs from output stream construction through the mesh
pipeline, before moving the result. Parsing ends before local feature
size, arc subdivision and periodic matching. The parse time includes
constructing internal records, some of which a direct path would
still need. These numbers measure the work exposed to optimisation.
No direct-reader speedup was measured. Both templates are meshed once,
regardless of copy count. Reusing an existing mesh across positions
or loading an H3 cache bypasses this conversion. Larger drawings or
many small uncached models may have different costs.

## Comparing full rings and sectors

We repeated the [six-point sector study](sector-outputs.md) for both
seam signs, both resolutions and linear and nonlinear 1117 steel.
The new runs used explicit tiles, packed PCG for linear problems and
exact Newton for nonlinear problems, with the AMD interface and local
Gram updates on nonlinear full rings. Independent full rings retained
all unknowns and the alternating control reversed both magnets and
winding turns. We used no post-mesh projection in the new runs.

| Mesh | Sector nodes / triangles, pinned | Sector nodes / triangles, round-trip | Ring nodes / triangles, round-trip |
|---|---:|---:|---:|
| Coarse | 19,061 / 37,320 | 18,898 / 37,012 | 112,512 / 222,072 |
| Dense | 40,329 / 79,750 | 40,694 / 80,496 | 243,108 / 482,976 |

| Maximum absolute sector-to-ring difference | Coarse | Dense |
|---|---:|---:|
| Torque, pinned (N·m) | 2.83e−5 | 2.65e−5 |
| Torque, pinned with seam projection (N·m) | 3.77e−11 | 6.96e−11 |
| Torque, round-trip (N·m) | 5.32e−11 | 8.16e−11 |
| Force component, round-trip (N) | 1.91e−9 | 5.10e−10 |
| Mapped potential, round-trip (Wb/m) | 6.69e−13 | 1.62e−12 |
| Series linkage, round-trip (Wb-turn) | 5.03e−14 | 7.62e−14 |
| Series voltage, round-trip (V) | 9.09e−13 | 2.27e−12 |

All 48 round-trip comparisons passed the same-geometry gates. Every
ring node was covered within 3.56e−16 m. Native and expanded sector
fields matched byte for byte. AGE loads and currents agreed exactly,
with linkage differences up to 1.08e−15 Wb-turn and voltage differences
up to 3.98e−13 V. The earlier projected and pinned records are from
the archived explicit-tile controls. The new runs exercised the basic
scalar query. They did not repeat the optional winding-force and
peak-steel checks.

**Agreement under rotation does not establish physical accuracy.**
Projection preserves connectivity but adjusts the seam coordinates.
Increasing stream precision also affects interior geometry and numeric
mesh controls, changing the triangulation. For the dense periodic
nonlinear sector at 5° the torque was −0.017834 N·m pinned, −0.017912
with projection and −0.003082 with round-trip input. The largest
shift from pinned torque was 0.00546 N·m coarse and 0.01475 N·m
dense. Treat these as sensitivity to remeshing. No solver speed or
accuracy ranking follows from these different meshes.

## Recommendation

1. Preserve numeric precision in the upstream in-memory writer. Keep
   the xfemm pin and production defaults unchanged pending validation.
   Keep the weld tolerance as a validity check. Increasing it cannot
   recover lost input coordinates.
2. Compare the new meshes with independent redraws and a refinement
   sequence around torque zeros. Requalify AGE and circuit results and
   update mesh-count controls explicitly before adopting a new pin.
3. Isolate [H3 cache](../meshed-template-cache.md) versions. We created
   a coarse linear sector cache with the pinned build and loaded it
   using the experimental build. All six packed-PCG field exports
   matched the old 19,061-node result byte for byte. A fresh cache gave
   18,898 nodes and reproduced the uncached experimental result. H3
   stores the backend name but omits its revision. Use fresh paths now
   and version the meshing recipe on migration.
4. If larger input workloads justify a direct record path, split record
   decoding from common geometry preparation in Tangle. Retain one
   implementation of arc subdivision, matching and air-gap handling.
   Check parity against the round-trip reader before comparing speed.

## Reproduction

The [runner](seam_precision.py) and [source preparation and timing
script](seam_bridge.py) use the same [build and BLAS setup](sector-outputs.md#reproduction)
as the previous study. Use xfemm `50e564621a77030478055f4bcb09b148c7b9a0bb`
and Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`. The measured
builds relinked the same Release objects with each Tangle variant.
The following uses separate source trees to keep CMake's source-relative
binary directories independent. Start from the repository root with
`TANGLE_SOURCE_DIR` pointing to that Tangle checkout. Set up CHOLMOD,
PETSc and GNU time as in the linked study.

```sh
set -eu
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 docs/benchmarks/seam_bridge.py prepare "$TANGLE_SOURCE_DIR" "$work/clock" --timed
python3 docs/benchmarks/seam_bridge.py prepare "$TANGLE_SOURCE_DIR" "$work/solve"
for variant in clock/stock clock/roundtrip solve/roundtrip; do
    tree="$work/$variant/xfemm"
    mkdir -p "$tree"
    git archive HEAD | tar -x -C "$tree"
    cmake -S "$tree/cfemm" -B "$tree/build" -DCMAKE_BUILD_TYPE=Release \
      -DTANGLE_PROVIDER=local -DTANGLE_SOURCE_DIR="$work/$variant" \
      -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON \
      -DXFEMM_ENABLE_NEWTON_CHOLMOD=ON -DXFEMM_ENABLE_TRACE_REPLAY=ON
    cmake --build "$tree/build" -j3 --target tiled_seam_probe
done
python3 docs/benchmarks/seam_bridge.py measure \
  "$work/clock/stock/xfemm/cfemm/bin/tiled_seam_probe" \
  "$work/clock/roundtrip/xfemm/cfemm/bin/tiled_seam_probe"
tree="$work/solve/roundtrip/xfemm"
cmake --build "$tree/build" -j3 --target instanced_solver_benchmark
python3 docs/benchmarks/seam_precision.py "$work/results" \
  "$tree/cfemm/bin/instanced_solver_benchmark"
```

For the solver study, each solution used one worker. Up to three
independent correctness jobs ran concurrently. Solver timings were
excluded. The script runs sequentially by default. Use a fresh result
directory per build. Add `--report-only` to the last command to
validate the saved fields and regenerate the comparison CSV.
