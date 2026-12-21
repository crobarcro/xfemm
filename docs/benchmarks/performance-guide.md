# Machine performance from meshing to moving nonlinear rings

**Choose by workload.** For a single conventional drawing, try packed PCG
or PETSc before changing the mesh. For many fixed-permeability ring
positions, explicit cached condensation paid for itself within three
positions in L9. For nonlinear sectors, ordinary solvers won M7. For the
two nonlinear ring motion studies, packed exact Newton was fastest.
None of these measurements justifies a universal solver switch.

[Techniques](#what-changed) · [Timings](#measured-comparisons) ·
[Trade-offs](#how-to-choose) · [Open PETSc investigation](https://github.com/crobarcro/xfemm/issues/155)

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

## Measured comparisons

Each table below is a section of the same comparison, grouped by the
clock being measured. **Times are seconds, memory is peak process RSS
in MiB** unless a different quantity is labelled. A percentage is
100 × (row time / comparator time − 1). Negative saves time. Each
comparison gives the comparator's seconds as well. Read across one row,
never multiply percentages down the tables. Where a variant has two
parents, the named control defines the comparison.

**Untiled** means the independently meshed conventional xfemm drawing
of the same extent and drive. The sector has 19,052 conventional versus
40,329 tiled nodes. The ring has 101,773 versus 240,906. A comparison
therefore includes discretisation differences. A dash means no matching
measurement. A native ordinary solve of all tiled rows, a materialised
copy of those rows and an offline full LU are three different controls.
None substitutes for the original drawing. In particular, dividing a
nine-position sweep by one conventional I1 solve would misrepresent both.

### Meshing and cold starts

The [historical as-drawn measurements](../instanced-mesh-benchmark.md)
use repeated session medians. Each cell gives mesh / solve seconds.
The percentage compares solve time. The two conventional rows in each extent
use different backends on their own conventional drawings.


| Machine and variant | Mesh / median solve s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| sector · legacy · conventional | 0.21 / 2.96 | — | — | 28.4 |
| sector · legacy · materialized | 0.04 / 6.04 | 2.96 (+104.1%) | conventional 2.96 (+104.1%) | 72.0 |
| sector · legacy · native | 0.04 / 5.49 | 2.96 (+85.5%) | materialized 6.04 (-9.1%) | 30.4 |
| sector · petsc · conventional | 0.18 / 1.48 | — | — | 79.9 |
| sector · petsc · materialized | 0.03 / 2.86 | 1.48 (+93.2%) | conventional 1.48 (+93.2%) | 130.8 |
| sector · petsc · native | 0.03 / 2.84 | 1.48 (+91.9%) | materialized 2.86 (-0.7%) | 104.1 |
| full · legacy · conventional | 0.98 / 28.74 | — | — | 130.8 |
| full · legacy · materialized | 0.03 / 88.46 | 28.74 (+207.8%) | conventional 28.74 (+207.8%) | 381.0 |
| full · legacy · native | 0.03 / 102.79 | 28.74 (+257.7%) | materialized 88.46 (+16.2%) | 124.7 |
| full · petsc · conventional | 0.99 / 20.62 | — | — | 291.7 |
| full · petsc · materialized | 0.03 / 73.66 | 20.62 (+257.2%) | conventional 20.62 (+257.2%) | 604.5 |
| full · petsc · native | 0.03 / 74.53 | 20.62 (+261.4%) | materialized 73.66 (+1.2%) | 420.9 |

These zero-current, 0° tests used three solves per process and PETSc
3.19.6 with ILU(3). Compare within a backend and extent. Runners differed.
H3 separately took **0.0406 s** to mesh and write the sector versus
**0.0119 s** to reload (−71%). The 856 KiB file is disk usage.

### I1 nonlinear baseline

[Raw I1 runs](i1.csv) · [Method](i1.md). One observation per cell.
At 5°, phase peaks are 0, 1.25 or 5 A. Asymmetric reverses one slot.
Legacy means packed. Global and template are native PETSc with reusable
GAMG. H1 and H2 each branch from template. H12 adds H1 to H2.
Checked cold uses residual verification. Warm moves to 5.25° and its
preceding cold solve is context only. RSS at that point is cumulative.

| Machine and variant | Solve s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| 360° · zero · conventional | 21.02 | — | — | 155.8 |
| 360° · zero · materialized | 40.62 | 21.02 (+93.3%) | conventional 21.02 (+93.3%) | 355.6 |
| 360° · zero · native | 41.03 | 21.02 (+95.2%) | materialized 40.62 (+1.0%) | 145.4 |
| 360° · zero · template | 46.81 | 21.02 (+122.7%) | native 41.03 (+14.1%) | 317.4 |
| 360° · loaded · conventional | 22.83 | — | — | 154.2 |
| 360° · loaded · materialized | 58.20 | 22.83 (+155.0%) | conventional 22.83 (+155.0%) | 355.7 |
| 360° · loaded · native | 46.20 | 22.83 (+102.4%) | materialized 58.20 (-20.6%) | 145.4 |
| 360° · loaded · global | 62.40 | 22.83 (+173.4%) | native 46.20 (+35.1%) | 317.4 |
| 360° · loaded · template | 72.27 | 22.83 (+216.6%) | global 62.40 (+15.8%) | 317.2 |
| 360° · loaded · H1 | 62.91 | 22.83 (+175.6%) | template 72.27 (-12.9%) | 322.5 |
| 360° · loaded · H2 | 53.61 | 22.83 (+134.9%) | template 72.27 (-25.8%) | 341.6 |
| 360° · loaded · H12 | 50.41 | 22.83 (+120.8%) | H2 53.61 (-6.0%) | 345.9 |
| 360° · loaded · checked cold | 56.93 | 22.83 (+149.4%) | template 72.27 (-21.2%) | 328.4 |
| 360° · loaded · warm move | 30.26 | — | checked cold 56.93 (-46.9%) | 419.2 |
| 360° · saturated · conventional | 31.52 | — | — | 155.4 |
| 360° · saturated · materialized | 73.25 | 31.52 (+132.4%) | conventional 31.52 (+132.4%) | 355.9 |
| 360° · saturated · native | 60.69 | 31.52 (+92.5%) | materialized 73.25 (-17.2%) | 145.5 |
| 360° · saturated · template | 48.97 | 31.52 (+55.3%) | native 60.69 (-19.3%) | 317.3 |
| 360° · asymmetric · materialized | 50.34 | — | — | 354.1 |
| 360° · asymmetric · native | 50.79 | — | materialized 50.34 (+0.9%) | 145.5 |
| 360° · asymmetric · template | 47.99 | — | native 50.79 (-5.5%) | 318.2 |
| 60° · zero · conventional | 2.93 | — | — | 38.1 |
| 60° · zero · materialized | 4.98 | 2.93 (+69.9%) | conventional 2.93 (+69.9%) | 74.4 |
| 60° · zero · native | 4.71 | 2.93 (+60.8%) | materialized 4.98 (-5.4%) | 39.0 |
| 60° · zero · template | 5.90 | 2.93 (+101.4%) | native 4.71 (+25.2%) | 71.1 |
| 60° · loaded · conventional | 3.42 | — | — | 38.8 |
| 60° · loaded · materialized | 6.42 | 3.42 (+87.5%) | conventional 3.42 (+87.5%) | 74.2 |
| 60° · loaded · native | 4.96 | 3.42 (+44.8%) | materialized 6.42 (-22.7%) | 39.1 |
| 60° · loaded · global | 5.65 | 3.42 (+64.9%) | native 4.96 (+13.9%) | 71.0 |
| 60° · loaded · template | 6.02 | 3.42 (+76.0%) | global 5.65 (+6.7%) | 71.0 |
| 60° · loaded · H1 | 5.96 | 3.42 (+74.0%) | template 6.02 (-1.1%) | 73.3 |
| 60° · loaded · H2 | 5.87 | 3.42 (+71.4%) | template 6.02 (-2.6%) | 75.1 |
| 60° · loaded · H12 | 5.67 | 3.42 (+65.6%) | H2 5.87 (-3.4%) | 77.2 |
| 60° · loaded · checked cold | 6.29 | 3.42 (+83.8%) | template 6.02 (+4.5%) | 71.0 |
| 60° · loaded · warm move | 3.31 | — | checked cold 6.29 (-47.4%) | 95.4 |
| 60° · saturated · conventional | 4.13 | — | — | 38.8 |
| 60° · saturated · materialized | 7.22 | 4.13 (+74.9%) | conventional 4.13 (+74.9%) | 74.2 |
| 60° · saturated · native | 6.35 | 4.13 (+53.7%) | materialized 7.22 (-12.1%) | 39.1 |
| 60° · saturated · template | 5.84 | 4.13 (+41.5%) | native 6.35 (-8.0%) | 71.0 |

### Storage, ordering and assembly experiments

[Packed storage](packed-pcg.md) uses 5 A at 5°, including ordering.
Ring template memory is the increase in peak RSS from the earlier
experiment. [Serial PETSc](serial-machine.md) gives totals over eight
operating points, then a separate three-solve H series. Memory there
is median peak RSS. The rows marked volume time only that assembly phase.

| Machine and variant | Timed scope s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| sector · CM · linked | 11.42 | — | — | 79.7 |
| sector · CM · packed | 6.02 | — | linked 11.42 (-47.2%) | 82.5 |
| sector · template · linked | 10.10 | — | — | 79.7 |
| sector · template · packed | 5.18 | — | linked 10.10 (-48.7%) | 82.5 |
| sector · RCM · linked | 11.33 | — | — | 79.7 |
| sector · RCM · packed | 5.44 | — | linked 11.33 (-52.0%) | 82.5 |
| ring · CM · linked | 518.21 | — | — | 372.3 |
| ring · CM · packed | 74.23 | — | linked 518.21 (-85.7%) | 393.5 |
| ring · template · packed | 62.57 | — | linked 549.34 (-88.6%) | +21.30 |
| ring · eight solves · CM ILU | 551.64 | — | — | 355.0 |
| ring · eight solves · template ILU | 383.38 | — | CM ILU 551.64 (-30.5%) | 300.1 |
| ring · eight solves · CM GAMG | 307.38 | — | CM ILU 551.64 (-44.3%) | 359.8 |
| ring · eight solves · template GAMG | 302.49 | — | CM GAMG 307.38 (-1.6%) | 319.3 |
| ring · three solves · template GAMG | 113.07 | — | — | 319.3 |
| ring · three solves · H1 | 114.14 | — | template GAMG 113.07 (+0.9%) | 325.3 |
| ring · three solves · H2 | 112.91 | — | template GAMG 113.07 (-0.1%) | 343.6 |
| ring · three solves · H12 | 113.80 | — | H2 112.91 (+0.8%) | 347.9 |
| sector · volume · legacy H1 | 0.2900 | — | off 0.3140 (-7.6%) | 39.8 |
| sector · volume · PETSc H1 | 0.5120 | — | off 0.5960 (-14.1%) | 81.8 |
| sector · volume · legacy H2 | 0.1740 | — | off 0.2350 (-26.0%) | 42.7 |

### Linear condensation development

[Offline LU](linear-sweep.md) is the median total for 17 captured
positions including factor updates and recovery, excluding FEM assembly.
L4 reports factor plus formation time only, with packed Schur storage.
L5 reports retained solve time only. L6 reports complete native session
solve totals and maximum recovery payload. L7 and L8 sum solves within
each sweep and take the median over orders. Their RSS and L5 RSS are for
**shared comparison processes**, so the isolated L9 numbers below
are preferable. The GAMG subset in L8 uses the indicated explicit
control. Read [L4](native-schur.md), [L5](native-retained.md),
[L6](native-recovery.md), [L7](native-reuse.md) and [L8](native-implicit.md)
for the separate clocks and correctness gates.

| Machine and variant | Timed scope s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| ring · LU · full | 18.74 | — | — | 444.2 |
| ring · LU · tiles | 11.73 | — | full 18.74 (-37.4%) | 746.0 |
| ring · LU · triples | 9.86 | — | tiles 11.73 (-15.9%) | 645.8 |
| sector · LU · full | 2.04 | — | — | 103.6 |
| sector · LU · tiles | 1.49 | — | full 2.04 (-27.0%) | 132.3 |
| sector · LU · triples | 1.44 | — | tiles 1.49 (-3.6%) | 163.9 |
| L4 · sector · packed · tiles × 3 | 7.13 | — | — | Schur 1.69 |
| L4 · sector · packed · triples × 3 | 11.59 | — | tiles 7.13 (+62.5%) | Schur 0.97 |
| L4 · ring · packed · tiles × 3 | 42.50 | — | — | Schur 10.14 |
| L4 · ring · packed · triples × 3 | 80.30 | — | tiles 42.50 (+89.0%) | Schur 5.84 |
| L4 · sector · petsc · tiles × 3 | 6.28 | — | — | Schur 1.69 |
| L4 · sector · petsc · triples × 3 | 11.11 | — | tiles 6.28 (+77.0%) | Schur 0.97 |
| L4 · ring · petsc · tiles × 3 | 37.85 | — | — | Schur 10.14 |
| L4 · ring · petsc · triples × 3 | 77.41 | — | tiles 37.85 (+104.5%) | Schur 5.84 |
| L5 · sector · packed · tiles × 3 | 1.13 | — | — | 79.2 |
| L5 · sector · packed · triples × 3 | 0.3957 | — | tiles 1.13 (-65.0%) | 79.2 |
| L5 · anti · packed · tiles × 3 | 0.6090 | — | — | 79.1 |
| L5 · anti · packed · triples × 3 | 0.4456 | — | tiles 0.6090 (-26.8%) | 79.1 |
| L5 · ring · packed · tiles × 4 | 9.89 | — | — | 335.7 |
| L5 · ring · packed · triples × 4 | 4.45 | — | tiles 9.89 (-55.0%) | 335.7 |
| L5 · sector · petsc · tiles × 3 | 6.68 | — | — | 120.1 |
| L5 · sector · petsc · triples × 3 | 4.00 | — | tiles 6.68 (-40.2%) | 120.1 |
| L5 · anti · petsc · tiles × 3 | 6.32 | — | — | 113.2 |
| L5 · anti · petsc · triples × 3 | 2.35 | — | tiles 6.32 (-62.9%) | 113.2 |
| L5 · ring · petsc · tiles × 4 | 115.38 | — | — | 606.9 |
| L5 · ring · petsc · triples × 4 | 50.26 | — | tiles 115.38 (-56.4%) | 606.9 |
| L6 · sector · legacy · triples · keep × 3 | 11.90 | — | ordinary 3.11 (+282.8%) | payload 11.81 |
| L6 · sector · legacy · tiles · keep × 3 | 6.99 | — | ordinary 3.11 (+124.9%) | payload 10.13 |
| L6 · sector · legacy · triples · refactor × 3 | 25.99 | — | ordinary 3.97 (+555.0%) | payload 4.40 |
| L6 · sector · legacy · tiles · refactor × 3 | 13.78 | — | ordinary 3.97 (+247.2%) | payload 4.38 |
| L6 · sector · petsc · triples · keep × 3 | 12.99 | — | ordinary 6.90 (+88.3%) | payload 11.81 |
| L6 · sector · petsc · tiles · keep × 3 | 10.48 | — | ordinary 6.90 (+51.9%) | payload 10.13 |
| L6 · sector · petsc · triples · refactor × 3 | 29.53 | — | ordinary 9.53 (+209.8%) | payload 4.40 |
| L6 · sector · petsc · tiles · refactor × 3 | 18.42 | — | ordinary 9.53 (+93.2%) | payload 4.38 |
| L6 · anti · packed · triples · keep × 3 | 9.43 | — | ordinary 2.66 (+254.7%) | payload 11.81 |
| L6 · anti · packed · tiles · keep × 3 | 6.04 | — | ordinary 2.66 (+127.1%) | payload 10.13 |
| L6 · anti · packed · triples · refactor × 3 | 17.16 | — | ordinary 3.38 (+407.3%) | payload 4.40 |
| L6 · anti · packed · tiles · refactor × 3 | 14.52 | — | ordinary 3.38 (+329.2%) | payload 4.38 |
| L6 · ring · packed · triples · keep × 4 | 92.51 | — | ordinary 60.69 (+52.4%) | payload 70.88 |
| L6 · ring · packed · tiles · keep × 4 | 60.34 | — | ordinary 60.69 (-0.6%) | payload 60.78 |
| L6 · ring · packed · triples · refactor × 4 | 144.34 | — | ordinary 61.74 (+133.8%) | payload 26.40 |
| L6 · ring · packed · tiles · refactor × 4 | 89.07 | — | ordinary 61.74 (+44.2%) | payload 26.27 |
| L7 · sector · loads · tiles · packed | 6.32 | — | fresh 14.92 (-57.6%) | 144.8 |
| L7 · sector · loads · triples · packed | 6.30 | — | fresh 19.84 (-68.3%) | 142.7 |
| L7 · sector · positions · tiles · packed | 16.85 | — | fresh 39.54 (-57.4%) | 154.5 |
| L7 · sector · positions · triples · packed | 13.62 | — | fresh 59.96 (-77.3%) | 155.6 |
| L7 · ring · loads · tiles · packed | 43.17 | — | fresh 105.12 (-58.9%) | 705.5 |
| L7 · ring · loads · triples · packed | 47.38 | — | fresh 171.00 (-72.3%) | 750.1 |
| L7 · ring · positions · tiles · packed | 103.75 | — | fresh 294.40 (-64.8%) | 803.1 |
| L7 · ring · positions · triples · packed | 107.13 | — | fresh 468.27 (-77.1%) | 808.9 |
| L7 · sector · loads · tiles · gamg | 24.68 | — | fresh 30.96 (-20.3%) | 171.8 |
| L7 · sector · positions · triples · gamg | 71.15 | — | fresh 131.38 (-45.8%) | 172.5 |
| L8 · sector · loads · tiles · packed | 5.93 | — | explicit 7.74 (-23.5%) | 151.1 |
| L8 · sector · loads · triples · packed | 7.14 | — | explicit 8.55 (-16.5%) | 156.5 |
| L8 · sector · positions · tiles · packed | 11.92 | — | explicit 15.20 (-21.6%) | 164.4 |
| L8 · sector · positions · triples · packed | 16.12 | — | explicit 17.33 (-7.0%) | 168.3 |
| L8 · ring · loads · tiles · packed | 59.67 | — | explicit 49.66 (+20.2%) | 772.6 |
| L8 · ring · loads · triples · packed | 61.30 | — | explicit 43.47 (+41.0%) | 820.8 |
| L8 · ring · positions · tiles · packed | 135.37 | — | explicit 108.12 (+25.2%) | 843.2 |
| L8 · ring · positions · triples · packed | 130.35 | — | explicit 85.95 (+51.6%) | 887.2 |
| L8 · sector · loads · tiles · gamg | 18.70 | — | explicit 33.47 (-44.1%) | 174.8 |
| L8 · sector · positions · triples · gamg | 46.88 | — | explicit 67.91 (-31.0%) | 192.0 |

### L9 isolated linear comparisons

[Individual solves](native-qualification.csv) · [Totals](native-qualification-summary.csv).
Steel has constant relative permeability 1,777. Six sector loads or seven
ring loads include a return to zero. Only the ring has a slot reversal.
Both position sweeps have 17 angles over 0–60°. The explicit ring and
implicit sector finalists use H1/H2 and template ordering, as do ordinary
controls. Fresh forces reconstruction. Cold permits reuse without a
field seed. Warm additionally permits the preceding field as a guess.

For these and the other isolated runs below, the first number is the
median of the sum of solve times within each process. The second is
the median end-to-end series time including preparation and FPProc.
**Changes compare solve time**. Use the second number for a throughput
decision. Memory is maximum isolated RSS. There are four sector orders
in L9 and two runs elsewhere. The linked files keep individual runs.

#### Sector · loads

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed-cold | 5.18 / 6.59 | — | — | 89.9 |
| packed-warm | 5.89 / 7.41 | — | packed-cold 5.18 (+13.8%) | 90.3 |
| gamg-cold | 14.14 / 16.06 | — | packed-cold 5.18 (+173.2%) | 115.9 |
| gamg-warm | 14.86 / 16.87 | — | gamg-cold 14.14 (+5.1%) | 113.2 |
| implicit-fresh | 9.54 / 10.99 | — | packed-cold 5.18 (+84.3%) | 111.4 |
| implicit-cold | 4.20 / 5.81 | — | implicit-fresh 9.54 (-55.9%) | 115.0 |
| implicit-warm | 3.71 / 5.14 | — | implicit-cold 4.20 (-11.8%) | 119.9 |

#### Sector · positions

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed-cold | 15.31 / 19.33 | — | — | 100.6 |
| packed-warm | 19.56 / 24.31 | — | packed-cold 15.31 (+27.8%) | 97.4 |
| gamg-cold | 39.41 / 44.41 | — | packed-cold 15.31 (+157.4%) | 121.9 |
| gamg-warm | 46.08 / 52.09 | — | gamg-cold 39.41 (+16.9%) | 121.9 |
| implicit-fresh | 35.51 / 40.66 | — | packed-cold 15.31 (+131.9%) | 118.2 |
| implicit-cold | 10.41 / 14.81 | — | implicit-fresh 35.51 (-70.7%) | 125.4 |
| implicit-warm | 10.66 / 15.15 | — | implicit-cold 10.41 (+2.4%) | 123.0 |

#### Ring · loads

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed-cold | 93.70 / 108.01 | — | — | 443.4 |
| packed-warm | 126.69 / 145.19 | — | packed-cold 93.70 (+35.2%) | 436.7 |
| gamg-cold | 159.31 / 174.94 | — | packed-cold 93.70 (+70.0%) | 686.0 |
| gamg-warm | 190.32 / 208.26 | — | gamg-cold 159.31 (+19.5%) | 724.7 |
| tiles-fresh | 119.43 / 136.74 | — | packed-cold 93.70 (+27.5%) | 622.4 |
| tiles-cold | 44.76 / 62.39 | — | tiles-fresh 119.43 (-62.5%) | 656.8 |
| tiles-warm | 46.98 / 65.14 | — | tiles-cold 44.76 (+5.0%) | 658.7 |
| triples-fresh | 156.07 / 173.35 | — | packed-cold 93.70 (+66.6%) | 608.0 |
| triples-cold | 46.61 / 62.38 | — | triples-fresh 156.07 (-70.1%) | 665.6 |
| triples-warm | 43.14 / 62.39 | — | triples-cold 46.61 (-7.5%) | 667.3 |

#### Ring · positions

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed-cold | 243.86 / 280.80 | — | — | 464.9 |
| packed-warm | 256.68 / 292.79 | — | packed-cold 243.86 (+5.3%) | 463.5 |
| gamg-cold | 384.15 / 420.90 | — | packed-cold 243.86 (+57.5%) | 731.0 |
| gamg-warm | 457.86 / 499.57 | — | gamg-cold 384.15 (+19.2%) | 686.0 |
| tiles-fresh | 234.85 / 270.98 | — | packed-cold 243.86 (-3.7%) | 652.7 |
| tiles-cold | 94.70 / 132.26 | — | tiles-fresh 234.85 (-59.7%) | 686.9 |
| tiles-warm | 85.02 / 120.07 | — | tiles-cold 94.70 (-10.2%) | 688.9 |
| triples-fresh | 452.92 / 498.26 | — | packed-cold 243.86 (+85.7%) | 632.2 |
| triples-cold | 79.97 / 117.83 | — | triples-fresh 452.92 (-82.3%) | 695.5 |
| triples-warm | 77.78 / 115.37 | — | triples-cold 79.97 (-2.7%) | 697.4 |

### Nonlinear sector

[M3](native-symbolic.csv) isolates factor construction over two tooth
drives including corrections. Memory here is the maximum reported symbolic
payload. M1–M2 and M4–M6 ran verification solves in the same processes.
Use [M7](native-newton-qualification.md) for the complete comparison of
their production-like variants.

| Machine and variant | Factor s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| legacy · tiles · 25 updates | 5.76 | — | rebuild 47.10 (-87.8%) | symbolic 6.96 |
| legacy · triples · 25 updates | 18.77 | — | rebuild 86.49 (-78.3%) | symbolic 7.74 |
| petsc · tiles · 24 updates | 7.01 | — | rebuild 44.52 (-84.3%) | symbolic 6.96 |
| petsc · triples · 25 updates | 12.35 | — | rebuild 108.67 (-88.6%) | symbolic 7.74 |

[M7 results](native-newton-qualification-summary.csv) include six
phase points with motion and a repeat, or two tooth drives. Global
means global GAMG, gamg alone means template GAMG, and a GAMG suffix
selects the trace backend. Bare tiles or triples use packed exact
Newton. Lagged and short are full PCG with a 128 or 32 iteration
preconditioner trial. Every warm row compares with its own cold row.

#### Phase · nonlinear sector

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed-cold | 100.81 / 104.02 | — | — | 93.7 |
| packed-warm | 39.79 / 41.97 | — | packed-cold 100.81 (-60.5%) | 93.9 |
| global-cold | 60.48 / 63.29 | — | packed-cold 100.81 (-40.0%) | 130.8 |
| global-warm | 38.37 / 41.13 | — | global-cold 60.48 (-36.6%) | 130.6 |
| gamg-cold | 63.19 / 65.38 | — | global-cold 60.48 (+4.5%) | 133.2 |
| gamg-warm | 45.49 / 48.24 | — | gamg-cold 63.19 (-28.0%) | 131.2 |
| tiles-cold | 76.80 / 79.27 | — | packed-cold 100.81 (-23.8%) | 122.3 |
| tiles-warm | 51.65 / 54.28 | — | tiles-cold 76.80 (-32.7%) | 122.3 |
| triples-cold | 91.30 / 93.36 | — | tiles-cold 76.80 (+18.9%) | 117.8 |
| triples-warm | 51.03 / 53.31 | — | triples-cold 91.30 (-44.1%) | 113.9 |
| tiles-gamg-cold | 229.14 / 231.77 | — | tiles-cold 76.80 (+198.4%) | 126.0 |
| tiles-gamg-warm | 112.63 / 115.13 | — | tiles-gamg-cold 229.14 (-50.8%) | 125.9 |
| triples-gamg-cold | 194.28 / 197.07 | — | triples-cold 91.30 (+112.8%) | 122.7 |
| triples-gamg-warm | 102.28 / 104.62 | — | triples-gamg-cold 194.28 (-47.4%) | 121.7 |
| hybrid-cold | 343.34 / 346.30 | — | tiles-cold 76.80 (+347.1%) | 132.3 |
| hybrid-warm | 168.32 / 170.79 | — | hybrid-cold 343.34 (-51.0%) | 130.7 |
| hybrid-gamg-cold | 595.26 / 597.62 | — | tiles-gamg-cold 229.14 (+159.8%) | 234.7 |
| hybrid-gamg-warm | 248.39 / 250.40 | — | hybrid-gamg-cold 595.26 (-58.3%) | 259.2 |
| lagged-tiles-cold | 300.61 / 303.12 | — | tiles-cold 76.80 (+291.4%) | 141.8 |
| lagged-tiles-warm | 109.67 / 112.23 | — | lagged-tiles-cold 300.61 (-63.5%) | 139.7 |
| lagged-triples-cold | 186.94 / 189.46 | — | triples-cold 91.30 (+104.7%) | 134.9 |
| lagged-triples-warm | 73.02 / 75.39 | — | lagged-triples-cold 186.94 (-60.9%) | 134.9 |
| short-tiles-cold | 376.35 / 378.46 | — | lagged-tiles-cold 300.61 (+25.2%) | 163.7 |
| short-tiles-warm | 138.77 / 140.91 | — | short-tiles-cold 376.35 (-63.1%) | 133.6 |
| short-triples-cold | 248.26 / 250.65 | — | lagged-triples-cold 186.94 (+32.8%) | 142.0 |
| short-triples-warm | 100.78 / 103.20 | — | short-triples-cold 248.26 (-59.4%) | 135.7 |

#### Tooth · nonlinear sector

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed-cold | 38.12 / 39.35 | — | — | 87.4 |
| packed-warm | 30.73 / 31.79 | — | packed-cold 38.12 (-19.4%) | 87.7 |
| global-cold | 22.57 / 23.65 | — | packed-cold 38.12 (-40.8%) | 129.0 |
| global-warm | 25.98 / 27.57 | — | global-cold 22.57 (+15.1%) | 127.5 |
| gamg-cold | 22.07 / 22.99 | — | global-cold 22.57 (-2.2%) | 126.3 |
| gamg-warm | 31.43 / 32.86 | — | gamg-cold 22.07 (+42.4%) | 126.1 |
| tiles-cold | 27.08 / 28.21 | — | packed-cold 38.12 (-29.0%) | 122.3 |
| tiles-warm | 29.02 / 30.01 | — | tiles-cold 27.08 (+7.2%) | 122.4 |
| triples-cold | 33.84 / 34.72 | — | tiles-cold 27.08 (+25.0%) | 110.2 |
| triples-warm | 36.48 / 37.37 | — | triples-cold 33.84 (+7.8%) | 110.0 |
| tiles-gamg-cold | 85.18 / 86.20 | — | tiles-cold 27.08 (+214.5%) | 125.9 |
| tiles-gamg-warm | 79.37 / 80.34 | — | tiles-gamg-cold 85.18 (-6.8%) | 125.9 |
| triples-gamg-cold | 47.72 / 48.51 | — | triples-cold 33.84 (+41.0%) | 119.7 |
| triples-gamg-warm | 64.47 / 65.51 | — | triples-gamg-cold 47.72 (+35.1%) | 124.8 |
| hybrid-cold | 150.36 / 151.53 | — | tiles-cold 27.08 (+455.2%) | 129.6 |
| hybrid-warm | 114.07 / 114.91 | — | hybrid-cold 150.36 (-24.1%) | 129.4 |
| hybrid-gamg-cold | 224.92 / 225.89 | — | tiles-gamg-cold 85.18 (+164.1%) | 234.6 |
| hybrid-gamg-warm | 206.24 / 207.12 | — | hybrid-gamg-cold 224.92 (-8.3%) | 234.4 |
| lagged-tiles-cold | 118.87 / 120.01 | — | tiles-cold 27.08 (+338.9%) | 159.6 |
| lagged-tiles-warm | 110.68 / 111.76 | — | lagged-tiles-cold 118.87 (-6.9%) | 159.6 |
| lagged-triples-cold | 75.71 / 76.69 | — | triples-cold 33.84 (+123.7%) | 136.5 |
| lagged-triples-warm | 67.30 / 68.24 | — | lagged-triples-cold 75.71 (-11.1%) | 136.7 |
| short-tiles-cold | 140.72 / 141.69 | — | lagged-tiles-cold 118.87 (+18.4%) | 160.5 |
| short-tiles-warm | 140.84 / 141.79 | — | short-tiles-cold 140.72 (+0.1%) | 160.4 |
| short-triples-cold | 86.92 / 87.77 | — | lagged-triples-cold 75.71 (+14.8%) | 138.6 |
| short-triples-warm | 103.52 / 104.78 | — | short-triples-cold 86.92 (+19.1%) | 138.5 |

### Distorted full machines

The compact case is a complete two-pole annulus. Ring means the full
12-pole machine. Each row totals session solve times over its own poses.
[J7](static-offset.csv) uses five linear stationary offsets. Redraw
solves are the independent conventional full geometry on a different
mesh. The previous control expands the same distorted triangles. Memory
is stored / expanded mesh only. [N2](motion-reuse-ring.csv) uses three
linear cases with fresh versus cached operators. Memory there is maximum
key + factor + Schur payload.

| Machine and variant | Solve s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| J7 · ring · legacy · native | 221.89 | 225.75 (-1.7%) | expanded 252.45 (-12.1%) | mesh 5.75 / 48.63 |
| J7 · ring · petsc · native | 99.81 | 136.19 (-26.7%) | expanded 141.79 (-29.6%) | mesh 5.75 / 48.63 |
| N2 · ring · legacy · panels | 95.59 | — | fresh 137.74 (-30.6%) | cache 129.20 |
| N2 · ring · petsc · panels | 324.09 | — | fresh 407.51 (-20.5%) | cache 129.20 |
| N2 · ring · legacy · global | 143.21 | — | fresh 183.64 (-22.0%) | cache 122.20 |
| N2 · ring · petsc · global | 164.32 | — | fresh 216.00 (-23.9%) | cache 122.20 |

[N3](linear-motion.md) compares six compact linear poses or two
translated ring positions. Ring redraw times are counted once per pose
in each comparison, never added to session time. The independent mesh
is a physical reference. Its runtime ratio includes different mesh
density and formulation. Native rows compare against the materialised
reference. Panel and global refer to air ownership, not node order.
Implicit uses its own PCG. The backend label identifies the companion
control. Isolated memory was not recorded for these session paths.

| Machine and variant | Solve s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| compact · legacy · none · native | 0.1586 | — | expanded 0.2214 (-28.4%) | — |
| compact · legacy · panels · explicit | 0.3699 | — | native 0.1586 (+133.2%) | — |
| compact · legacy · global · explicit | 0.3470 | — | native 0.1586 (+118.7%) | — |
| compact · legacy · panels · implicit | 0.3332 | — | explicit 0.3699 (-9.9%) | — |
| compact · legacy · global · implicit | 0.3035 | — | explicit 0.3470 (-12.5%) | — |
| compact · petsc · none · native | 0.5536 | — | expanded 0.7783 (-28.9%) | — |
| compact · petsc · panels · explicit | 0.7370 | — | native 0.5536 (+33.1%) | — |
| compact · petsc · global · explicit | 0.6328 | — | native 0.5536 (+14.3%) | — |
| compact · petsc · panels · implicit | 0.6346 | — | explicit 0.7370 (-13.9%) | — |
| compact · petsc · global · implicit | 0.4698 | — | explicit 0.6328 (-25.8%) | — |
| ring · legacy · panels · native | 71.06 | 82.33 (-13.7%) | expanded 91.27 (-22.1%) | — |
| ring · legacy · panels · explicit | 93.66 | 82.33 (+13.8%) | native 71.06 (+31.8%) | — |
| ring · legacy · panels · implicit | 67.26 | 82.33 (-18.3%) | explicit 93.66 (-28.2%) | — |
| ring · legacy · global · native | 52.55 | 72.95 (-28.0%) | expanded 64.82 (-18.9%) | — |
| ring · legacy · global · explicit | 85.41 | 72.95 (+17.1%) | native 52.55 (+62.5%) | — |
| ring · legacy · global · implicit | 47.43 | 72.95 (-35.0%) | explicit 85.41 (-44.5%) | — |
| ring · petsc · panels · native | 18.25 | 36.16 (-49.5%) | expanded 35.95 (-49.2%) | — |
| ring · petsc · panels · explicit | 283.70 | 36.16 (+684.5%) | native 18.25 (+1454.5%) | — |
| ring · petsc · panels · implicit | 54.74 | 36.16 (+51.4%) | explicit 283.70 (-80.7%) | — |
| ring · petsc · global · native | 21.84 | 23.57 (-7.3%) | expanded 42.98 (-49.2%) | — |
| ring · petsc · global · explicit | 120.53 | 23.57 (+411.4%) | native 21.84 (+451.9%) | — |
| ring · petsc · global · implicit | 37.44 | 23.57 (+58.8%) | explicit 120.53 (-68.9%) | — |

[N4](nonlinear-motion.md) uses eight compact points including
mixed displacement, ovality and lobing. The ring schedule has four
points covering a dynamic offset, added ovality, an unchanged repeat
after rejection and asymmetric current. Fresh rebuilds an ordinary
session. Cold and warm name requested policies. Geometry changes can
still force a cold start. Isolated RSS first becomes available for
the moving nonlinear ring in N6.

| Machine and variant | Solve s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| compact · legacy · fresh | 1.05 | — | — | — |
| compact · legacy · ordinary-cold | 1.04 | — | fresh 1.05 (-0.5%) | — |
| compact · legacy · ordinary-warm | 0.8479 | — | ordinary-cold 1.04 (-18.6%) | — |
| compact · legacy · panels-cold | 1.37 | — | ordinary-cold 1.04 (+31.4%) | — |
| compact · legacy · panels-warm | 1.16 | — | panels-cold 1.37 (-15.0%) | — |
| compact · legacy · global-cold | 1.41 | — | ordinary-cold 1.04 (+35.8%) | — |
| compact · legacy · global-warm | 1.17 | — | global-cold 1.41 (-17.5%) | — |
| compact · legacy · hybrid-cold | 4.24 | — | ordinary-cold 1.04 (+307.1%) | — |
| compact · legacy · hybrid-warm | 3.51 | — | hybrid-cold 4.24 (-17.1%) | — |
| compact · legacy · lagged-cold | 5.82 | — | ordinary-cold 1.04 (+459.0%) | — |
| compact · legacy · lagged-warm | 3.28 | — | lagged-cold 5.82 (-43.7%) | — |
| compact · petsc · fresh | 2.79 | — | — | — |
| compact · petsc · ordinary-cold | 2.64 | — | fresh 2.79 (-5.5%) | — |
| compact · petsc · ordinary-warm | 2.22 | — | ordinary-cold 2.64 (-15.9%) | — |
| compact · petsc · panels-cold | 3.36 | — | ordinary-cold 2.64 (+27.4%) | — |
| compact · petsc · panels-warm | 2.60 | — | panels-cold 3.36 (-22.6%) | — |
| compact · petsc · global-cold | 5.87 | — | ordinary-cold 2.64 (+122.7%) | — |
| compact · petsc · global-warm | 3.85 | — | global-cold 5.87 (-34.4%) | — |
| compact · petsc · hybrid-cold | 5.69 | — | ordinary-cold 2.64 (+115.7%) | — |
| compact · petsc · hybrid-warm | 4.69 | — | hybrid-cold 5.69 (-17.6%) | — |
| compact · petsc · lagged-cold | 3.43 | — | ordinary-cold 2.64 (+30.0%) | — |
| compact · petsc · lagged-warm | 2.74 | — | lagged-cold 3.43 (-20.2%) | — |
| ring · legacy · fresh | 569.69 | — | — | — |
| ring · legacy · ordinary-warm | 354.67 | — | fresh 569.69 (-37.7%) | — |
| ring · legacy · exact-warm | 153.74 | — | ordinary-warm 354.67 (-56.7%) | — |
| ring · petsc · fresh | 323.26 | — | — | — |
| ring · petsc · ordinary-warm | 261.61 | — | fresh 323.26 (-19.1%) | — |
| ring · petsc · exact-warm | 648.94 | — | ordinary-warm 261.61 (+148.1%) | — |

### Isolated nonlinear motion

[N6](motion-cost.md) has three rotor-fixed poses over 0.5° with original
1117 steel and strong magnets. [The follow-up](fixed-motion.md) has
nine stator-fixed poses over 30°, bonded magnets and annealed steel,
H1/H2 on every path and GAMG interpolation reuse within each solve.
The repeat and rejected movement are excluded. Each exact row compares
to the corresponding ordinary packed solver. Compare all-in seconds with
the faster PETSc control for the practical decision.

#### Rotor-fixed ring

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed | 219.60 / 227.75 | — | — | 527.2 |
| gamg | 136.70 / 144.93 | — | packed 219.60 (-37.8%) | 678.0 |
| exact | 106.31 / 114.13 | — | packed 219.60 (-51.6%) | 582.7 |

#### Stator-fixed ring

| Machine and variant | Solve / all-in s | Untiled s (change) | Previous method, s (change) | Memory MiB |
|---|---:|---:|---|---:|
| packed | 703.95 / 735.29 | — | — | 459.2 |
| gamg | 397.18 / 427.90 | — | packed 703.95 (-43.6%) | 707.3 |
| global | 391.88 / 421.20 | — | gamg 397.18 (-1.3%) | 754.1 |
| exact | 319.85 / 350.32 | — | packed 703.95 (-54.6%) | 612.1 |

## How to choose

### Mesh once, then decide how much to expand

On the loaded ring in I1, conventional meshing took 1.619 s and native
template meshing took 0.043 s. The subsequent solve took 22.83 versus
46.20 s. The native path still solves around 2.37 times as many field
unknowns as that conventional drawing. The large win in meshing does
not offset the extra solver work in this example. The cleaner test of
compression compares **identical triangles**. Moving from materialised
to native there reduced peak RSS from 355.7 to 145.4 MiB and solve time
from 58.20 to 46.20 s. With a reversed slot it saved similar memory
but was slightly slower.

The sector imposes periodicity, so six times its time cannot predict the
ring. Use a sector only for compatible excitation and geometry. A welded
ring can represent an independent tooth, eccentric pull and asymmetric
phases. The [independent G5.8 check](../instanced-mesh-benchmark.md#qualified-independent-full-ring-test)
used 249,405 conventional and 304,968 tiled nodes. Its 2,078 / 1,507 s
and 1.35 / 2.14 GiB for legacy / PETSc include three paths, verification
matrices and post-processing. They do not give an isolated speed ratio.

A template file saves repeated meshing across processes. A long-lived
session also saves rebuilding welds and permutations. H6 authoring,
frame support, transactional updates and diagnostic counters are enabling
features without separate speed measurements. Distinguish persistent
mesh bytes from working memory for unknowns, preconditioners, factors
and FPProc. The I1 ring's stored mesh alone was 2.25 MiB versus 36.67
MiB expanded. The process needs considerably more.

### Spend the time where the backend needs it

Packing made the largest difference to the linked-list ring solver.
The initial conversion can cost more than the entire solve when the
initial residual already passes. Ordering affects locality and the
preconditioner itself. Template ordering cut I1 ring ordering from
0.151 s to 0.011 s, yet its closing seam raised element bandwidth
from 1,580 to 212,476 in the ordering study. Time the solver as well.

GAMG often reduces iterations sharply. On I1 load, global GAMG used
773 iterations and native packed used 6,228, yet packed finished first.
Setup, per-iteration cost and constrained assembly matter. The separate
[PETSc 3.22 convergence study](petsc-322-ring.md) checks tolerances and
iteration limits. A change in mesh, version or tolerance needs its own
control. H1 can spend its savings on validation and lookups. H2 helps
most when repeated Newton steps contain many constant linear elements.
The serial three-solve comparison reduced the volume phase from 7.67
to 6.70 s with both switches, while total time grew by 0.73 s.

### Eliminate only when the operator can pay back setup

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

In L9 the four cached explicit ring variants beat the fastest ordinary
prefix by the fourth load or third position in both runs. The retained
systems had 6,120 tile rows or 3,504 triple rows. Triples reduce trace
work but increase local fill and initial cost. The cached explicit
paths reached 697.4 MiB versus 464.9 MiB for packed controls. Implicit
tiles avoid dense trace storage but revisit interiors in every action.
They consistently paid back by the fourth warm sector load. Sector
position results varied and explicit methods won L8 on the full ring.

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
checks and a possible retry can erase that advantage. Compare the
complete schedule, including reversals, rather than just the easiest
unchanged repeat.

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
A smaller trace can make each implicit action much dearer. On N4 the
full-ring packed exact path saved 57% over ordinary warm packed while
the PETSc trace cost 2.48 times ordinary warm PETSc. The compact
nonlinear ring favoured ordinary solves. [N5](../native-session-options.md)
exposes the choices across languages without separate gateway speed claims.

For scale, the following **whole verification job** high-water marks
include multiple solutions and reference data. They cannot be assigned
to individual variants in the distorted tables.

| Shared full-ring job | Packed MiB | PETSc MiB |
|---|---:|---:|
| [J7](static-offset.md) | 1,844.5 | 2,267.1 |
| [N2](motion-reuse.md) panels / global | 795.0 / 767.6 | 1,345.3 / 1,278.8 |
| [N3](linear-motion.md) panels / global | 2,678.3 / 2,649.7 | 3,405.0 / 3,279.8 |
| [N4](nonlinear-motion.md) | 772.3 | 1,151.4 |

### Which improvement is worth testing next?

N6 reached 2.90 T outside the original 2.46 T table. The longer
stator-fixed experiment changed the magnet and used a handbook curve
with a 2.413 T upper knot. Every Newton evaluation stayed below 2.334 T.
This checks the numerical operating range, without validating a specific
steel batch. Both motion studies favoured exact packed tiles. Differences
between studies cannot be attributed to eccentricity alone.

The nine-position results saved 78.06 and 55.24 s against the fastest
ordinary control in each order. Assembly alone accounted for 61.59 and
51.75 s of the difference. [Issue #155](https://github.com/crobarcro/xfemm/issues/155)
tracks profiling of constraint handling and PETSc finalisation. That
investigation can change the fastest comparator.

The serial local phase took 119.17 / 126.80 s. Perfect two-way scaling
would save about 17–18% overall, including work that may need serial
insertion. Halving just the factor time saves about 9%. The proposed O2
test therefore includes private Schur work and a deterministic merge,
with fresh ordinary and serial comparisons, a 10% end-to-end target
and a 5 GiB process limit. Those percentages are scenarios. The
[serial report](fixed-motion.md) defines the acceptance test.
