# Machine performance at comparable mesh sizes

**The clearest gains are in meshing and memory.** On a loaded full
ring, generating the tiled mesh took 0.024–0.046 s on average, against
3.056–4.529 s for the whole drawing. Native peak memory fell by 54%
at the coarse resolution and 51% at the dense resolution. Both paths
still solve the entire welded field.

**Solve time depends on how the tiles are used.** At 1.25 A with
packed PCG, expanding the tiles before solving was quickest of the
three basic ring paths in both runs at both resolutions. Using the native
representation took 16% and 11% longer than expanding on average, but
saved 55% and 59% of peak memory. The native solve averaged 29% and
11% less time than the untiled drawing. The latter comparison reversed
in the first dense run. On this shared machine the same coarse untiled
solve took 22.51 and 43.87 s. Treat the means as observations. More runs are needed for
reliable predictions.

[Cold results](#loaded-cold-solves-zero-current-and-saturation) ·
[Solver changes](#solver-and-assembly-changes) · [Techniques](#what-changed) ·
[Raw measurements](matched-cold.csv) · [Reproduction](#reproduce)

The [earlier measurements](https://github.com/crobarcro/xfemm/blob/338b73356c84952d7dc9e2a39f771ccd75b30053/docs/benchmarks/performance-guide.md)
remain available for historical studies and combinations with no
matched backfill. The old comparison of a 101,773-node conventional ring
with 240,906 tiled nodes mixed mesh refinement with solver changes.
The new pairs differ by less than 0.05% in node count. Equal counts
alone do not guarantee equal accuracy, particularly for torque.

## How the comparison works

**Two independent drawings, three solver paths.** The coarse target is the
original full or sector FEMM drawing. The dense target is the published
two-template machine. For each target the other drawing was sized using
node counts alone. No test uses six copies of a sector solve as a timing
for a ring. The full field has six rotor and 36 stator tiles. The sector
has one rotor and six stator tiles with periodic ends.

* **Untiled** triangulates the entire conventional drawing and uses the
  ordinary materialised solver. The main control uses packed PCG. The
  linked-row control measures the earlier storage algorithm on current
  code. This is a backfill with the same build for each path.
* **Expanded** meshes two templates, places them, welds shared nodes and
  creates ordinary solver arrays. Comparing this with untiled includes
  any difference in triangle distribution, equation ordering and
  conditioning, even with nearly equal system dimensions.
* **Native** starts from the same welded triangles as expanded and stores
  repeated geometry once. Each welded node still gets its own unknown.
  Comparing these rows isolates the change of solver path. It includes
  each path's setup, ordering and convergence policy within the stated clock.

### Why the earlier counts differed

The FEMM drawings requested a 15° minimum angle and the templates 30°.
In a mesh-only check, setting just the tiled minimum to 15° gave 129,522
ring nodes, down from 240,906. Setting the full drawing to 30° gave
284,149, up from 101,773. Tangle also caps unconstrained areas using
the squared bounding-box diagonal divided by 10,000. A small template
therefore gets a tighter default. A FEMM label carries a diameter,
whereas the JSON property is an area. Welding removes duplicate seam
nodes. There is no requirement for a tiled field to be twice as large.

| Target | Untiled controls | Tiled controls | Node gap | Triangle gap |
|---|---|---|---:|---:|
| Coarse ring | Original 15° | 15°, size 1.428125 mm | 0.011% | 0.546% |
| Dense ring | 28°, diameter cap 2.09375 mm | Original 30° | 0.015% | 0.256% |
| Coarse sector | Original 15° | 15°, size 1.265625 mm | 0.047% | 0.035% |
| Dense sector | 28°, diameter cap 2.3875 mm | Original 30° | 0.040% | 0.033% |

Gaps are absolute differences divided by the untiled count. In generated
dense drawings, replace automatic diameters and cap larger ones. In
coarse templates, set the maximum area to the square of the stated size
for all regions using the mesher's explicit override. Keep the geometry,
welds, material definitions, turns and sliding boundaries. The two
extents were calibrated separately. The checked-in fixtures and production
defaults are unchanged.

## Loaded cold solves, zero current and saturation

These are fresh [I1](i1.md) runs at 5° with the original 1117 Steel,
NdFeB 40 MGOe and 10⁻⁸ model precision. The three currents are
(I, −I/2, −I/2) A with I = 1.25 A for the main comparison. The repeats
reverse the path order. Mesh and setup are two-run means in seconds.
Setup is session synchronisation, including ordering. Solve covers one
session solve without FPProc. The RSS column gives the higher process
peak through the solve. Negative percentages mean less solve time.
Expanded compares with untiled, native with expanded.

The second table for each extent shows run 1 solve seconds for all
three drives. Work counters and component times are for the 1.25 A
column. Stored and expanded sizes refer to the mesh alone. A native
solver can use the compressed mesh directly but still stores a full
field and global system.

### Full ring at 5°

| Mesh and path | Nodes | Mesh s | Setup s | Solve 1 / 2 s | Mean s | vs untiled | vs previous | RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 101,773 | 3.056 | 0.387 | 22.51 / 43.87 | 33.19 | — | — | 154.6 |
| coarse · Expanded | 101,784 | 0.026 | 0.545 | 15.74 / 24.94 | 20.34 | -38.7% | -38.7% | 157.7 |
| coarse · Native | 101,784 | 0.024 | 0.069 | 19.92 / 27.36 | 23.64 | -28.8% | +16.2% | 71.5 |
| dense · Untiled | 240,870 | 4.529 | 0.586 | 76.14 / 87.30 | 81.72 | — | — | 298.3 |
| dense · Expanded | 240,906 | 0.052 | 1.835 | 68.49 / 62.55 | 65.52 | -19.8% | -19.8% | 356.5 |
| dense · Native | 240,906 | 0.046 | 0.161 | 78.04 / 67.58 | 72.81 | -10.9% | +11.1% | 145.9 |

| First run | 0 A s | 1.25 A s | 5 A s | Assemblies | Iterations | Assembly s | Linear s | Stored MiB | Expanded MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 29.91 | 22.51 | 33.21 | 9 | 4,768 | 1.72 | 20.77 | 15.50 | 15.50 |
| coarse · Expanded | 21.64 | 15.74 | 24.64 | 9 | 4,629 | 1.21 | 14.51 | 15.46 | 15.46 |
| coarse · Native | 20.48 | 19.92 | 27.65 | 9 | 4,629 | 0.84 | 18.97 | 1.08 | 15.46 |
| dense · Untiled | 54.55 | 76.14 | 111.87 | 9 | 6,886 | 4.42 | 71.66 | 36.71 | 36.71 |
| dense · Expanded | 39.00 | 68.49 | 89.24 | 9 | 6,228 | 3.29 | 65.16 | 36.67 | 36.67 |
| dense · Native | 47.01 | 78.04 | 76.97 | 9 | 6,228 | 2.34 | 75.49 | 2.15 | 36.67 |

### Sector at 5°

| Mesh and path | Nodes | Mesh s | Setup s | Solve 1 / 2 s | Mean s | vs untiled | vs previous | RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 19,052 | 0.371 | 0.048 | 3.89 / 4.59 | 4.24 | — | — | 39.0 |
| coarse · Expanded | 19,061 | 0.034 | 0.100 | 3.07 / 3.37 | 3.22 | -24.1% | -24.1% | 41.9 |
| coarse · Native | 19,061 | 0.032 | 0.032 | 2.79 / 2.27 | 2.53 | -40.3% | -21.3% | 26.7 |
| dense · Untiled | 40,313 | 0.560 | 0.094 | 7.65 / 10.57 | 9.11 | — | — | 60.7 |
| dense · Expanded | 40,329 | 0.070 | 0.182 | 5.00 / 5.84 | 5.42 | -40.5% | -40.5% | 74.2 |
| dense · Native | 40,329 | 0.067 | 0.072 | 6.55 / 6.12 | 6.34 | -30.4% | +16.9% | 39.5 |

| First run | 0 A s | 1.25 A s | 5 A s | Assemblies | Iterations | Assembly s | Linear s | Stored MiB | Expanded MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 3.53 | 3.89 | 5.52 | 9 | 2,544 | 1.49 | 2.40 | 2.91 | 2.91 |
| coarse · Expanded | 2.30 | 3.07 | 2.83 | 9 | 2,215 | 1.13 | 1.94 | 2.88 | 2.88 |
| coarse · Native | 2.23 | 2.79 | 3.39 | 9 | 2,215 | 0.94 | 1.83 | 0.84 | 2.88 |
| dense · Untiled | 7.96 | 7.65 | 7.37 | 9 | 3,632 | 2.53 | 5.11 | 6.15 | 6.15 |
| dense · Expanded | 5.88 | 5.00 | 5.82 | 9 | 2,442 | 1.98 | 3.02 | 6.12 | 6.12 |
| dense · Native | 4.74 | 6.55 | 6.34 | 9 | 2,442 | 2.53 | 3.99 | 1.80 | 6.12 |

## Solver and assembly changes

For each 1.25 A cold solve the first comparison uses **untiled packed PCG**. The last column names the previous variant. Each cell shows solve seconds, peak MiB, change from untiled, then change from that previous variant. All four values use run 1. A negative percentage saves time.

### Full ring solver choices

| Method | Coarse · s, MiB, Δ untiled, Δ previous | Dense · s, MiB, Δ untiled, Δ previous | Previous |
|---|---:|---:|---:|
| Untiled linked | 54.28 · 146.6 · +141.1% · — | 172.75 · 284.6 · +126.9% · — | — |
| Untiled packed | 22.51 · 154.5 · — · -58.5% | 76.14 · 298.3 · — · -55.9% | Untiled linked |
| Native linked | 55.81 · 62.1 · +147.9% · +2.8% | 189.37 · 124.3 · +148.7% · +9.6% | Untiled linked |
| Native packed | 19.92 · 71.4 · -11.5% · -64.3% | 78.04 · 145.9 · +2.5% · -58.8% | Native linked |
| Template packed | 11.38 · 71.1 · -49.5% · -42.9% | 65.25 · 144.7 · -14.3% · -16.4% | Native packed |
| Untiled GAMG | 32.51 · 248.5 · +44.4% · +44.4% | 125.76 · 545.9 · +65.2% · +65.2% | Untiled packed |
| Expanded GAMG | 27.80 · 238.2 · +23.5% · -14.5% | 84.07 · 529.4 · +10.4% · -33.2% | Untiled GAMG |
| Native GAMG | 24.77 · 158.7 · +10.0% · -10.9% | 82.44 · 357.9 · +8.3% · -1.9% | Expanded GAMG |
| Reuse GAMG | 29.08 · 158.6 · +29.2% · +17.4% | 81.47 · 358.0 · +7.0% · -1.2% | Native GAMG |
| Template GAMG | 28.68 · 158.4 · +27.4% · -1.4% | 66.42 · 317.7 · -12.8% · -18.5% | Reuse GAMG |
| H1 | 32.14 · 160.5 · +42.8% · +12.1% | 64.25 · 322.7 · -15.6% · -3.3% | Template GAMG |
| H2 | 31.53 · 168.7 · +40.1% · +9.9% | 71.66 · 341.7 · -5.9% · +7.9% | Template GAMG |
| H1 + H2 | 22.32 · 170.6 · -0.9% · -29.2% | 65.25 · 346.7 · -14.3% · -8.9% | H2 |

### Sector solver choices

| Method | Coarse · s, MiB, Δ untiled, Δ previous | Dense · s, MiB, Δ untiled, Δ previous | Previous |
|---|---:|---:|---:|
| Untiled linked | 5.73 · 38.2 · +47.3% · — | 15.70 · 59.6 · +105.3% · — | — |
| Untiled packed | 3.89 · 39.0 · — · -32.1% | 7.65 · 60.7 · — · -51.3% | Untiled linked |
| Native linked | 6.30 · 25.1 · +61.8% · +9.8% | 10.67 · 36.5 · +39.5% · -32.0% | Untiled linked |
| Native packed | 2.79 · 26.7 · -28.3% · -55.7% | 6.55 · 39.4 · -14.4% · -38.7% | Native linked |
| Template packed | 2.45 · 26.6 · -37.0% · -12.2% | 6.11 · 39.3 · -20.1% · -6.6% | Native packed |
| Untiled GAMG | 3.79 · 58.5 · -2.5% · -2.5% | 10.77 · 89.2 · +40.8% · +40.8% | Untiled packed |
| Expanded GAMG | 3.14 · 59.5 · -19.3% · -17.2% | 6.47 · 102.8 · -15.4% · -39.9% | Untiled GAMG |
| Native GAMG | 3.11 · 45.1 · -20.1% · -1.0% | 6.64 · 71.3 · -13.2% · +2.6% | Expanded GAMG |
| Reuse GAMG | 2.53 · 45.4 · -35.0% · -18.7% | 6.59 · 70.9 · -13.8% · -0.7% | Native GAMG |
| Template GAMG | 2.59 · 44.9 · -33.5% · +2.3% | 6.39 · 71.1 · -16.5% · -3.1% | Reuse GAMG |
| H1 | 2.49 · 46.0 · -36.0% · -3.8% | 6.71 · 73.6 · -12.3% · +5.0% | Template GAMG |
| H2 | 2.67 · 47.2 · -31.3% · +3.3% | 7.00 · 75.2 · -8.5% · +9.7% | Template GAMG |
| H1 + H2 | 2.85 · 48.2 · -26.7% · +6.8% | 5.85 · 77.3 · -23.5% · -16.5% | H2 |

## Eccentric ring over nine positions

The [coarse runs](coarse-motion-summary.csv) backfill the [dense
stator-fixed study](fixed-motion.md). Both use annealed carbon steel
forgings, a bonded NdFeB magnet, 5 A balanced drive, 50 µm world-fixed
offset and 50 µm ovality, from 0° through 30° in 3.75° steps. These are
different materials from the concentric studies. All variants use the
same moving coordinates within a resolution, H1 and H2. GAMG reuses
interpolation. The untiled drawing has no measured equivalent for this
motion. The control is ordinary native packed PCG on all welded rows.

Each pair is run 1 / reverse order. Total includes preparation, edits,
validation, solution and FPProc. Diagnostics for a rejected move and
unchanged repeat follow the nine positions. Only the unchanged repeat
uses the previous field. RSS covers the entire process.

| Mesh and path | Solve s | Total s | RSS MiB | Total vs packed |
|---|---:|---:|---:|---:|
| Coarse · packed | 270.55 / 252.22 | 283.48 / 264.93 | 203.8 / 203.8 | — |
| Coarse · global GAMG | 180.74 / 208.70 | 194.22 / 223.16 | 320.4 / 320.4 | −31% / −16% |
| Coarse · template GAMG | 158.54 / 227.15 | 170.33 / 244.53 | 318.1 / 318.3 | −40% / −8% |
| Coarse · exact tiles | 164.57 / 153.66 | 179.39 / 166.57 | 266.6 / 266.7 | −37% / −37% |
| Dense · packed | 692.02 / 715.89 | 723.15 / 747.42 | 459.1 / 459.2 | — |
| Dense · global GAMG | 390.87 / 392.89 | 420.19 / 422.22 | 754.1 / 754.1 | −42% / −44% |
| Dense · template GAMG | 410.23 / 384.13 | 442.05 / 413.75 | 707.2 / 707.3 | −39% / −45% |
| Dense · exact tiles | 312.10 / 327.61 | 342.13 / 358.51 | 612.1 / 611.6 | −53% / −52% |

**The best ordinary solver matters.** On the coarse ring, exact tiles
took 5.3% longer than the best GAMG order in run 1 and 25.4% less in
run 2. Against the fastest ordinary cumulative time at each prefix,
there was no sustained lead in run 1 and a lead from the first point in
run 2. On the dense ring the savings were 18.6% and 13.4%, with a lead
from the first point both times. Keep the two densities separate. The
trace only shrank from 6,120 to 5,340 rows when going from 240,906 to
101,784 field nodes. The dense controls were recorded earlier, so the
time ratios above compare variants within the same resolution and run.

[All coarse points](coarse-motion.csv) passed the same field, load,
circuit, motion, rejected-edit and curve checks as the dense points.
The largest same-mesh potential difference was below 5.57e−14 and the
largest trial flux density below 1.985 T. Between resolutions, comparing
the nine exact fields through their observables gave maximum differences
of 0.0858 N m in torque, 0.0535 N in a force component and 0.000931 Wb
turns in linkage. The largest absolute dense torque was only 0.3814 N m.
Check convergence of the required output before selecting the coarse mesh.

```bash
bash docs/benchmarks/motion_cost.sh /tmp/coarse coarse
python3 -B docs/benchmarks/fixed_motion.py report /tmp/coarse --coarse --output /tmp/coarse
# For the original dense controls use stator and omit --coarse.
```

## What changed

The development has branches. The middle column names the simpler implementation
that each technique extends. A simulation can combine several rows.

| Technique | Starting point | What changed |
|---|---|---|
| Conventional xfemm | Original drawing | Mesh the entire .fem drawing and build explicit solver nodes and elements. A conventional sector is a separate periodic problem. Only a full drawing can represent arbitrary slot asymmetry. |
| [Tangle and matching seams](../instanced-mesh-implementation-plan.md) | Independently drawn geometry and Triangle compatibility path | Generate compatible boundary subdivisions, including paired cuts, before joining occurrences. The pinned Tangle backend supplies the boundary matching used by the tiled machine. The experiment does not isolate a mesher-only speedup over Triangle. |
| Materialised instances | Whole-drawing triangulation | Mesh one rotor and one slot template, transform occurrences, weld coincident seam nodes and expand to a conventional solver mesh. This removes repeated triangulation while retaining the original solver's data layout. |
| [Native instances](../instanced-mesh-benchmark.md) | Materialised instances | Traverse one logical mesh backed by templates and occurrence maps. Assemble one global field with independent unknowns after welding. Avoiding the expanded mesh saves storage even when the linear system is just as large. |
| Session and circular air-gap element (AGE) | Rebuilding per pose | Keep the mesh, numbering and ordering when currents or the relative angle change. Recompute the sliding coupling and loads. The AGE supports rotation without filling the band with a new set of triangles. |
| [H3 disk cache](../meshed-template-cache.md) | In-memory sessions | Save validated template meshes between processes. A reader still builds occurrence maps, boundaries and solver state. A changed mesher or input requires a new cache. |
| [Native results](../native-instanced-results.md) | Expanding before obtaining any result | Read solver-order fields through the logical mapping. Detailed FPProc measurements can still expand the field and geometry. Including this cost changes the economics of short sweeps. |
| [Packed PCG](packed-pcg.md) | Linked sparse rows and SSOR | Pack the assembled sparse rows for repeated real PCG passes. This trades conversion and extra memory for more sequential access, while preserving the iteration sequence within one ordering. |
| [Template ordering](../template-ordering.md) | Global Cuthill–McKee (CM) or reversed CM | Traverse each template with reverse CM once. Replay the order, numbering each weld on first visit. This saves setup work but the closing seam can span much of the matrix. |
| [PETSc CG and GAMG](../native-multigrid.md) | Packed PCG or PETSc incomplete LU (ILU) | Use a multilevel preconditioner on the assembled graph. Reusable GAMG can keep interpolation across Newton updates within an attempt. An entire hierarchy is not carried across moving geometries. |
| H1 geometric cache | Recompute every triangle contribution | Share eligible isotropic stiffness geometry after checking actual welded coordinates. Material coefficients, local sources and unsupported elements still need their own evaluation. |
| H2 volume batching | Independent element visits | Group compatible material, circuit and magnetisation cases and retain constant linear contributions during a nonlinear attempt. H12 combines batching with H1. The two caches save different work. |
| [H4–H5 and I2–I7](../instanced-mesh-identities.md) | One coarse mesh identity | Track topology, layout, coordinates, frames, interfaces, coefficients and loads separately. Immutable coordinates, atomic group edits, explicit ownership and separate insertion let the same element kernel serve ordinary and partitioned solves. Frame handling protects rotated materials. |
| [J displacement](../instanced-mesh-distortion.md) | Rigid template instances | Apply translation, rotation and smooth displacement to reference coordinates. Validate the mesh and refresh geometric quantities while retaining connectivity. An independent redraw checks whether moving the existing mesh preserves the physics. |
| [K eccentric motion](eccentric-machine.md) | Static distortion or concentric AGE alone | Move the rotor with a tapered air collar while preserving the circular interface. Stator-fixed and rotor-fixed offsets have different coordinate changes in the drawing. Use the correct frame for magnetisation and signed loads. |
| [L1–L3 partitions](l1.md) | One assembled linear system | Assign elements to owners and retain all shared, constrained and coupling rows needed across positions. Tiles use one owner per instance. Triples combine three adjacent stator slots, reducing interfaces at the cost of larger interiors. |
| [L4–L5 explicit Schur](native-schur.md) | Partitioned matrix with all unknowns | Factor each private interior, form a dense boundary correction in panels and assemble a smaller trace problem. A trace-only solution still lacks the interior field. |
| [L6 recovery](native-recovery.md) | Trace solve | Back-substitute every interior, either retaining its factor or refactoring when needed. This makes the full field, circuits and force available and permits full-equation residual checks. |
| [L7 exact reuse](native-reuse.md) | Fresh L6 elimination | Keep matching numerical factors and Schur blocks across load or AGE changes. Recompute the reduced loads. Sharing requires equivalent numerical blocks even if the topology is identical. |
| [L8 implicit Schur](native-implicit.md) | Explicit cached operators | Apply the correction by local solves during each trace PCG iteration. This avoids storing the dense correction, at the cost of many more triangular solves. |
| [L9 seed and qualification](native-qualification.md) | Cold linear sessions | Optionally initialise the full or retained solve from the preceding field. Compare against fresh factors and ordinary warm and cold controls, charging setup, recovery and post-processing. |
| [M1–M2 exact Newton](native-newton.md) | Linear condensation | Condense the current nonlinear tangent and RHS, reconstruct the field or correction, then update permeability. Localised tooth reversal tests whether numerical reuse remains valid in one saturated region. |
| [M3 symbolic reuse](native-symbolic.md) | Reanalyse every tangent | Retain the elimination order and fill pattern for each unchanged interior graph. Recompute the numerical factors when permeability changes. Changing partitions requires a compatible pattern or a rebuild. |
| [M4 hybrid](native-hybrid.md) | Condense every interior | Eliminate only linear winding and magnet regions, keeping changing steel in the global problem. This increases the number of rows solved together but permits numerical hits during Newton iteration. |
| [M5 warm Newton](native-warm.md) | Cold nonlinear solution | Reuse an eligible full field with residual verification. An unchanged repeat can finish after one assembly. A failed warm attempt can require a complete cold retry. |
| [M6–M7 lagged PCG](native-lagged.md) | Exact elimination on each step | Use old local factors as a preconditioner for the current full equations. Refresh and restart after a budget of 128 iterations or 32 in the short variant. Count discarded work. |
| [N1–N3 moving air](linear-motion.md) | Uniform tile ownership | Let moving air panels own private rows or leave the collar global. The first choice reduces trace size. The second isolates changed air from reusable interiors. Compare both explicit and implicit recovery with ordinary solves. |
| [N4–N6 combined sessions](motion-cost.md) | Separate motion and nonlinear experiments | Combine validated absolute poses, circuit updates, nonlinear elimination and eligibility checks. Public session selectors expose qualified combinations. N6 isolates full-ring costs with a rotor-fixed offset and ovality. |
| [Stator-fixed sweep](fixed-motion.md) | N6 warm rotor-relative motion | Turn through one pole pitch with a fixed world offset. Revalidate coordinates at every move, retain symbolic information, clear the warm field and compare with both reusable GAMG orderings plus H1/H2. The magnet and steel also change. |

## How to choose

### Mesh storage and working memory

On the dense ring, storing templates and mappings took 2.15 MiB against
36.67 MiB for the expanded mesh, a 94% reduction. The process used
145.9 MiB even with native storage. Unknowns, matrix entries and solver
workspace still scale with the welded problem. Full post-processing
also needs working arrays. A long-lived session avoids remeshing and
reordering across current and sliding-angle changes. The H3 file cache
saves initial meshing across processes. This study times uncached starts.

A sector imposes periodicity on the field. Multiplying a sector timing
by six cannot predict the ring cost. Use a ring for local excitation,
asymmetric pull or eccentric motion that violates sector periodicity.

### Packing, ordering and assembly

Packing changed the untiled ring's solve from 54.28 to 22.51 s coarse
and 172.75 to 76.14 s dense with identical iteration counts and field
checksums within each pair. The cost was about 8 and 14 MiB. On tiny
problems conversion can dominate. See the [storage study](packed-pcg.md).

Template ordering reduced native packed time on both rings in the
single-run comparison. It changes the preconditioned iteration sequence
as well as the time to construct a permutation. Its closing seam can
span much of the matrix. Measure the solve and the order separately.

The plain GAMG rows request PETSc GAMG explicitly. Reuse enables native
interpolation reuse within a nonlinear attempt. Template GAMG then
changes the order. H1 and H2 each start from Template GAMG. Neither
alone consistently improved the total. Check the volume assembly time
in the CSV separately from constraint insertion, preconditioning and
linear iterations. [Issue #155](https://github.com/crobarcro/xfemm/issues/155)
tracks PETSc assembly. [PETSc convergence](petsc-322-ring.md) depends
on the version, precision and iteration ceiling.

### Condensation and motion

Write the interior equations as Kii uᵢ + Kib uᵦ = fᵢ. Factor Kii once
when it is unchanged, solve against the coupling columns, and subtract
Kbi Kii⁻¹ Kib from Kbb. Apply the same elimination to the load. Solve
for the shared boundary field, then recover uᵢ by back-substitution.
The inverse denotes triangular solves. There is no dense inverse. A shared corner
or AGE stencil cannot be assigned privately just to get a smaller count.

The [offline prototype](linear-tiles.md) showed why workload matters.
A full ring LU reused for a load change took 0.0268 s to solve versus
0.0489 s for triples. Updating the angle and solving took 1.629 versus
0.297 s. This justified testing real sessions. The [block assembly
checks](native-blocks.md) and L1 ownership analysis measured correctness
and capacity before a complete solve existed. L5's smaller trace and
L6's recovery costs show why trace time alone is insufficient.

### Reuse structure more freely than numbers

The same steel template in [M2](native-tooth.md) reached 2.024 T in
one tooth with neighbours below 0.61 T. Its local tangent cannot be
shared by shape alone. Across M3, 20 symbolic builds and 473 hits still
required 493 numerical factors. M4 eliminated 10,723 of 40,329 rows
and reused 91.53% of its numerical factors in the cold checks. The large
remaining system outweighed the saving. Lagged factors are allowed to
approximate the preconditioner because the current equations still
control acceptance. Rejected iterations and refreshes can dominate.

On M7, an ordinary method won each matched sector series. Warm global
GAMG and packed traded the phase lead. Cold GAMG won the local reversal.
A seed helps when the previous field is sufficiently close. Residual
checks and rejected attempts count towards the total.

### Geometry determines which state survives

J7 and N3 used a 319,368-node ring with deformable air and separate
redraws. Their diagnostic timings include preparation or snapshot
capture and share verification work. A redraw is essential for signed
force and torque checks even when all same-mesh solutions agree.
[K6](eccentric-machine.md) used an independent air-filled disk to
check the circular sliding model. Its load and refinement results
are accuracy evidence without a paired solver benchmark.

[N1](partition-shift.md) found that a 0.1 mm translation preserved 36
stators but changed even the rigid rotor blocks at floating-point
precision. On N3, leaving the collar global increased retained rows
from 11,034 to 25,254 but cut builds after a shift from 42 to six.

## Reproduce

Run from the repository root. The cold and six-point benchmark sources
are at `654947d78262944260be669809feccd836814238` with the reporting
code added in `f7a51c7`. The machine was a shared Intel Xeon Platinum
8573C VM with four CPUs of quota, 16 GiB, GCC 14.2, CMake 4.5.1, Ninja,
Release, PETSc 3.22.5 complex and Open MPI 5.0.7. The Tangle library
was built from the pinned `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`.
The two production paths share the executable. The driver uses one
timed process at once, one rank and one BLAS/OpenMP thread. The host
is shared and CPU affinity was unrestricted.

Use Python 3 with NumPy and SciPy, GNU time and timeout. Use a new
results directory per build. Keep it in place to resume an interrupted
run. [Input generation](matched.py) uses the checked-in [radial
fixtures](../../mfemm/testing/radial_machine/FIXTURE_PROVENANCE.md).
Each cold row records the SHA-256 of the actual input, angle, method,
work, RSS and phase clocks. The size overrides are command arguments.
PETSc uses relative tolerance 10⁻¹² and a 4,000 iteration ceiling.
The model precision for the original cold workload is 10⁻⁸.

```bash
cmake -G Ninja -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build --target instanced_solver_benchmark native_machine_g5_5_test
python3 -B docs/benchmarks/test_native_qualification.py
mkdir -p /tmp/matched
python3 -B docs/benchmarks/matched.py cold /tmp/matched
python3 -B docs/benchmarks/matched.py series /tmp/matched
python3 -B docs/benchmarks/matched.py report /tmp/matched --output /tmp/matched
```

The [I1 source and controls](i1.md) document the original measurements.
Only the current build is used in the matched cold tables. The
[full-ring circuit](../circuit-verification.md) and [independent G5.8
reference](../instanced-mesh-benchmark.md#qualified-independent-full-ring-test)
remain separate validation studies. A matched node count does not
replace their physics checks.
