# Where to spend 150,000 nodes at 95% eccentricity

[Measurements](targeted-gap.csv) · [Driver](targeted_gap.py) · [Full sweep and material definitions](annular-sweep.md) · [Session API](../annular-motion.md)

**The default weighted stress force met the target.** Seven air layers on a
143,130-node mesh gave **1,962.66 N**, 0.91% below the refined
redraw at 95% eccentricity. The 318,792-node dense control gave
1,959.23 N (1.09% low). The smaller candidate uses 55% fewer nodes.
The best evidence favours refining the arcs, slot entrances and
adjacent materials together. Simply adding radial layers did little.
The same field gives a 1.76% difference by virtual work and the
90–95% force slope is 6.4% low. Treat this as a **force comparison
at one operating point**, not a stiffness qualification.

![Absolute radial force difference against the refined redraw for the mesh screen and final positions](targeted-gap.png)

The 91 cases produced 137 solved positions and three rejected placements.
The seven distinct passing mesh recipes include the controls on layer
count and regional sizing listed below. Repeats of the same recipe
are counted once here. The closest of the qualifying single-position
screens, `edge35`, gave 1,963.06 N at 147,234 nodes (0.89% low).
No tested mesh met the same 1% criterion by virtual work at 95%.

The left panel zooms in on meshes within 3.3% of the redraw. The dashed
line marks 1%. The right panel uses the same WST reference for both
force estimators.

## What counts as a pass?

Use the linear 12-pole, 36-slot full ring at zero rotation. Move the rotor
by +1.9 mm along x. The 2 mm nominal gap then has 100 µm of physical
clearance. Compare **signed rotor Fx** from FPProc's default weighted
stress tensor (WST) with the independently redrawn, remeshed G5.8
machine at the same pose. Require both

* absolute relative difference at most 1% from 1,980.72624 N
  (1,960.919 to 2,000.533 N, rounded), and
* strictly fewer than 150,000 **expanded, welded** nodes in the entire
  tiled solution, counting air, conductors and iron.

The reference uses 274,175 nodes. Repeating the independent redraw with
the coarse drawing gives 1,969.63946 N at 136,607 nodes, a 0.56% shift.
The reference itself has discretisation error. A pass measures agreement
with that calculation. It cannot certify 1% accuracy in the continuum
force, transverse load, stiffness, torque, saturated steel or a rotating
machine. The node ceiling applies to candidates, not the reference.

## What the mesher actually did

Use the same fixed ±10° stator window about the positive x axis for
every mesh. Include whole air triangles whose centroids are inside the
58.5 mm stator bore and outside the displaced 56.5 mm rotor circle.
This excludes air deep inside slots and between magnets. The sum of
triangle areas approximates the window area because edges are not
clipped. Count each triangle once, including triangles at welded seams.
Measure the span of each triangle projected onto the stator tangent at
its centroid, its shortest altitude, its smallest angle and its aspect
ratio (longest side divided by shortest altitude). Percentiles are
unweighted order statistics at floor((n−1)p). The window minimum angle
differs from the global placement diagnostic.

### Local resolution at 100 µm clearance

| Mesh | Full nodes | Window triangles | Median tangent span, µm | Median altitude, µm | Median aspect | Min angle, ° | Fx, N |
|---|---:|---:|---:|---:|---:|---:|---:|
| Coarse redraw | 136,607 | 2,423 | 56.1 | 23.1 | 2.67 | 15.00 | 1,969.64 |
| Refined redraw | 274,175 | 1,135 | 124.7 | 35.0 | 3.40 | 15.07 | 1,980.73 |
| A original | 103,902 | 496 | 502.8 | 12.0 | 37.49 | 1.13 | 1,764.61 |
| B pitch only | 106,920 | 844 | 252.3 | 11.7 | 22.60 | 1.33 | 1,828.64 |
| C layers only | 106,062 | 740 | 503.5 | 6.0 | 81.12 | 0.62 | 1,763.90 |
| D pitch and layers | 111,240 | 1,332 | 252.3 | 5.9 | 42.85 | 1.23 | 1,833.65 |
| five08, 0.08° faces and traces, five layers | 149,874 | 4,634 | 89.6 | 6.9 | 13.61 | 1.42 | 1,944.09 |
| G dense | 318,792 | 4,980 | 125.9 | 6.7 | 19.12 | 1.59 | 1,959.23 |
| manual08-F | 143,130 | 7,603 | 90.4 | 5.1 | 18.10 | 1.34 | 1,962.66 |

The coarse redraw did put **4.9 times as many triangles** in the
narrow window as A. A redraw can adapt to the final gap while a
persistent mesh compresses its original rows. Doubling only radial
layers made the triangles flatter and changed the load by −0.71 N.
Halving the angular pitch gained 64.03 N for about 3,000 extra nodes.
But even the refined redraw has fewer triangles here than the coarse
redraw. Triangle shape, mesh orientation, field resolution outside
this window and stress recovery all matter. This is a controlled
comparison of meshing recipes, not a decomposition of their errors.

## Controls and trade-offs

The A–D comparison changes one quantity at a time. A uses the original
0.5° traces and three connecting layers. B halves the pitch. C doubles
the layers. D does both. These changes leave all solid sizing controls
alone. A finer trace can change nearby unstructured triangles because
the mesh is conforming. The label `faces` also caps the two air-facing
surfaces. `tip` limits the lengths of segments meeting those faces.
The W series moves both auxiliary traces, changing the width of the
structured strip without changing either physical surface. The usual
displacement tapers linearly between radii 56.501 and 58.499 mm.
The core series uses 56.525 and 58.475 mm instead. This leaves a thicker
rigid skin on either side and less room for compression in the middle.
The discrete virtual work calculation uses the same taper as placement.

* A–D, W, core and the other forced-area pilots use 15° and a forced
  (1.428125 mm)² area. Pinned Tangle applies a forced value **after**
  ordinary region sizing and replaces even smaller area limits. The
  arc and segment controls are independent of this override.
* E and F use the same global ceiling without forcing it. This admits
  tighter local area limits and restores automatic sizing elsewhere.
  Compare E-base with E-guard, and E-air with E-mouth, to isolate the
  collar and slot-mouth effects respectively. E and the pilot `pitch`
  tripped the existing non-air guard. Finer triangles can fall on the
  solid side of the taper when the face is represented by a coarse
  polygon. No force was recorded for a rejected placement.
* G reproduces the existing dense J7 control with 0.125° arcs, five
  layers, a 0.4 mm regional diameter and 0.125 mm in stator air.
  The json series uses the input angle and default mesher options.
* Budget cases force (2.2 mm)². Manual cases use that ceiling with
  automatic sizing disabled on the temporary Tangle input so that
  explicit smaller areas survive. Disabling automatic sizing also
  changes sizing near segment endpoints. Both groups change the bulk
  mesh. Their results cannot be attributed to gap refinement alone.

A diameter d means a maximum area of πd²/4. All lengths in the mesh
recipes are in mm except angular pitches and minimum angles in degrees.
Empty sizing fields leave the original input unchanged. A minimum angle
request is a meshing control on the undeformed templates. It places no
bound on the final angle after compression.

### Compare whole sweeps

Signed Fx in newtons, using the same positions, current, linear
materials and default weighted stress on all paths. Redraw node counts
change with position. The tiled rows use one mesh throughout.

| Mesh | 0% | 45% | 75% | 90% | 95% |
|---|---:|---:|---:|---:|---:|
| Refined redraw | 0.04 | 854.93 | 1,493.32 | 1,853.29 | 1,980.73 |
| Coarse redraw | 0.58 | 852.90 | 1,488.05 | 1,843.28 | 1,969.64 |
| A | ≈0 | 842.40 | 1,439.35 | 1,713.29 | 1,764.61 |
| B | ≈0 | 845.94 | 1,455.60 | 1,754.48 | 1,828.64 |
| C | ≈0 | 842.46 | 1,439.59 | 1,713.54 | 1,763.90 |
| D | ≈0 | 846.47 | 1,457.40 | 1,758.06 | 1,833.65 |
| E-sweep, guarded air refinement | ≈0 | 851.95 | 1,481.40 | 1,817.53 | 1,913.24 |
| F-sweep, including adjacent solids | ≈0 | 852.79 | 1,485.33 | 1,833.51 | 1,947.38 |
| G | ≈0 | 854.41 | 1,489.26 | 1,840.78 | 1,959.23 |
| Candidate | ≈0 | 854.26 | 1,489.40 | 1,843.35 | 1,962.66 |

E-sweep uses 178,056 nodes and 0.25° arcs with six layers. F-sweep
uses 189,414 nodes, 0.125° arcs, four layers, 0.14 mm air and 0.4 mm
adjacent sizing. These are broad comparisons. The following pilots
hold the candidate bulk settings fixed and isolate specific changes.

### Which local changes matter?

| 95% pilot | Nodes | Fx, N | Virtual work, N | Within both limits |
|---|---:|---:|---:|:---:|
| matched-base, original pitch and three layers | 35,076 | 1,724.25 | 1,677.44 | No |
| matched-arcs, 0.08° faces and traces, seven layers | 94,278 | 1,952.17 | 1,930.39 | No |
| matched-air, add both air collar limits | 110,778 | 1,952.39 | 1,933.83 | No |
| matched-mouth, add slot mouths to matched-air | 121,254 | 1,957.82 | 1,941.60 | No |
| matched-edge, add adjacent materials and arcs to matched-air | 134,886 | 1,959.12 | 1,940.72 | No |
| manual08-F, include both additions | 143,130 | 1,962.66 | 1,945.94 | Yes |
| Same, six layers | 138,630 | 1,961.08 | 1,945.62 | Yes |
| Same, eight layers | 147,630 | 1,962.88 | 1,946.15 | Yes |
| Same seven layers, omit collar area limits | 127,002 | 1,961.61 | 1,942.88 | Yes |
| Same seven layers, tighten mouths to 0.1 mm | 149,178 | 1,961.73 | 1,946.64 | Yes |
| Same seven layers, tighten adjacent diameter to 0.35 mm | 147,234 | 1,963.06 | 1,946.24 | Yes |
| No collar cap, 0.0625° pitch and faces, six layers | 146,016 | 1,962.57 | 1,943.63 | Yes |

The largest improvement comes from resolving the traces and faces.
At that pitch, decreasing the air area alone buys only 0.22 N for
16,500 nodes in the matched-arcs pair. Refining the adjacent regions
and slot entrances matters more. With those refinements already in
place, removing the air area limits saves 16,128 nodes and costs
1.04 N. Use the 127,002-node result as a screening observation. The
seven-layer candidate with both collar limits was selected for the
full repeated checks. Even that leaves just 1.74 N of headroom.

Leaving thicker rigid skins did not help here. With 0.1 mm collars,
0.1° pitch and eight layers, W08 gave 1,932.64 N versus 1,919.56 N
for core08 at the same 142,770 nodes. The core12 layout inverted a
triangle and was rejected despite positive physical clearance.

## Recommended test recipe

Use `manual08-F` for the qualified comparison. Keep the two original
auxiliary circles at one and two thirds of the gap. Retain six rotor
and 36 stator tiles and independent magnetic unknowns around 360°.

1. Set the template minimum angle request to 20°. Disable SmartMesh on
   the temporary mesher inputs. Set the default element size to 2.2 mm,
   with forcing off. This frees nodes elsewhere in the model.
2. Use 0.08° on the two matching traces (4,500 intervals each) and cap
   arcs with starting radii between 49 and 61 mm at 0.08°.
3. Limit both air collars and air inside the slot entrances to 0.125 mm
   area-equivalent diameter. Use 0.4 mm for other labels between radii
   48 and 60 mm, including magnets and inter-pole air. Keep any smaller
   existing area. Other label positions and all physical faces stay fixed.
4. Install seven layers once. Apply absolute translations from the
   original geometry using the usual taper. Rebuild the rotor mask on
   each solved field. At 95%, the minimum area ratio was 0.04810 and
   the minimum angle was 1.345°. The positive area test and the 100 µm
   physical clearance are necessary checks. Neither ensures accuracy.

This is a test-driver configuration. It does not change the production
mesher or session defaults. In particular the automatic-sizing switch
and area ceiling must accompany the fixture. Do not assume an ordinary
MATLAB or Octave JSON load will reproduce these counts.

### Repeated solutions on that mesh

| Offset | Redraw Fx, N | Tiled Fx, N | Absolute difference, N | Signed difference | Cold iterations | Warm iterations |
|---:|---:|---:|---:|---:|---:|---:|
| 0% | 0.041 | ≈0 | 0.041 | — | 86 | 86 |
| 45% | 854.93 | 854.26 | 0.67 | −0.078% | 87 | 83 |
| 75% | 1,493.32 | 1,489.40 | 3.92 | −0.263% | 91 | 85 |
| 90% | 1,853.29 | 1,843.35 | 9.94 | −0.536% | 100 | 93 |
| 95% | 1,980.73 | 1,962.66 | 18.07 | −0.912% | 118 | 105 |

Each process used one ordering. The warm process accepted all four
eligible seeds without a cold retry. Iterations fell from 482 to 452
(6.2%). Maximum absolute cold versus warm Fx difference was
1.33 × 10⁻⁹ N. Both paths preserve the same physical node correspondence.
At 95%, transverse force was −0.165 N versus −0.221 N (0.056 N
absolute difference). Torque about the displaced rotor centre was
−0.02510 versus −0.00647 Nm (0.01863 Nm absolute difference).
Phase-one linkage was 0.059023 versus 0.059595 Wb-turn. Total magnetic
energy was 15.9225 versus 15.9069 J and coenergy 63.2930 versus
63.3096 J. The radial result does not qualify the much smaller torque.

| Five-position run | Setup, s | Edits, s | Assembly, s | Linear, s | Solve, s | Post, s | Process, s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Candidate cold | 18.5 | 106.5 | 13.3 | 219.5 | 251.5 | 137.0 | 515.8 | 386 |
| Candidate warm | 14.0 | 110.4 | 10.1 | 155.9 | 180.9 | 125.7 | 434.1 | 403 |
| Dense G warm | 26.3 | 105.0 | 27.6 | 419.2 | 471.9 | 222.3 | 830.0 | 787 |

Assembly and linear times are included in solve time. The shared host
was busy enough that even the same cold first pose varied appreciably.
The iteration comparison is more useful than the wall-time ratio.

## Near-contact stiffness and force recovery

The close sweep uses 20 µm steps. Each slope is a backward difference
in N/mm. Reuse the [recorded independent close redraws](annular-sweep.csv)
at 91–94% only after reproducing both endpoints with the new driver.
The collector checks the endpoint node counts and loads. `work_x` is
the fixed-current derivative of the discrete coenergy on the same
tiled field. It provides a second force calculation, not a second mesh.

| Offset | Redraw, N | Candidate, N | Difference | Work, N | Redraw slope | Candidate slope |
|---:|---:|---:|---:|---:|---:|---:|
| 90% | 1,853.29 | 1,843.35 | −0.54% | 1,833.64 | — | — |
| 91% | 1,879.54 | 1,867.62 | −0.63% | 1,856.99 | 1,312 | 1,214 |
| 92% | 1,904.62 | 1,891.76 | −0.68% | 1,880.10 | 1,254 | 1,207 |
| 93% | 1,929.50 | 1,915.79 | −0.71% | 1,902.82 | 1,244 | 1,202 |
| 94% | 1,955.25 | 1,939.15 | −0.82% | 1,924.90 | 1,288 | 1,168 |
| 95% | 1,980.73 | 1,962.66 | −0.91% | 1,945.94 | 1,274 | 1,175 |

The 90–95% secant is 1,193 N/mm versus 1,274 N/mm, **6.4% low**.
Both force curves increase monotonically. The last step differs in
slope by 7.7%. The independent mesh changes between steps, so the
differences include remeshing noise. Measured smoothness over six
positions cannot certify a derivative for bearing dynamics.

At 95% the virtual-work estimate is 1.76% below the redraw WST.
The secant of tiled coenergy over each interval agrees with the mean
of the two endpoint work estimates within 0.12 N. This supports the
metric derivative implementation even though the two force estimates
still differ. There is also a separate mask effect. The forced-area
pilots `six12` and `area12` have identical node counts, window
measurements, coenergy and work. Changing the area labels changed
default WST from 1,933.81 to 1,935.09 N. FPProc uses regional sizing
in its mask coefficients even when a forced area overrides meshing.
A small passing margin must be interpreted in that context.

The `candidate-mask` repeat changes only post-processing. Retaining the
continuous mask instead of thresholding its nodal values gives 1,955.98 N
on the same field. The corresponding [unrounded independent measurement](annular-sweep.md)
(`mask-redraw`) was 1,981.73 N, a 1.30% difference. The candidate
therefore passes the default RNFoundry-style WST comparison only.
For stiffness work, refine both sides of the narrow gap further and
check a sequence of independent redraws, virtual work and both masks.
Avoid selecting a mesh by the smallest single stress error.

## Reproduction

Use the [annular Release build and fixture digests](annular-sweep.md#reproduction).
The study uses the benchmark instrumentation in `c7885d0` on PR #189
and the subsequent mask repeat in the same branch.
The recorded runs used GCC 14.2, pinned Tangle
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc` and complex PETSc 3.22.5.
Use the same linearised 1117 steel (relative permeability 1777), NdFeB
40 MGOe and phase currents (1.25, −0.625, −0.625) A on both paths.
The session enables template ordering, H1, H2 and native multigrid.
The driver requests GAMG, relative tolerance 1e−12, 4,000 iterations
maximum and one BLAS and OpenMP thread. It uses the existing independent
drawing preparation, solver executable, 80 minute process timeout and
5 GiB peak RSS check.

```bash
python3 docs/benchmarks/targeted_gap.py runs/gap --build build
python3 docs/benchmarks/targeted_gap.py runs/gap --collect runs/gap/results.csv
# Optional chart from the checked-in CSV, requires Matplotlib
MPLBACKEND=Agg python3 docs/benchmarks/targeted_gap_plot.py
```

Repeat `--case` to select individual runs. A shorter reproduction of the
primary comparison is

```bash
python3 docs/benchmarks/targeted_gap.py runs/gap --build build \
  --case refined-redraw --case candidate-cold --case candidate-warm \
  --case candidate-close --case candidate-mask
```

Inspect `load` records in the resulting `.out` files for a subset. Each generated JSON file
contains a tiled drawing before the benchmark applies its solver,
mesher and assembly settings. The JSON alone does not encode those
options. The collector expects the full set. A single-position pilot
starts cold even if its mode permits subsequent seeds. Check `seeded`
and `retry` for actual use. Per-process elapsed seconds and peak KiB
repeat on every row for that process. Do not sum them over positions.
Mesh time includes setup, edit time includes placement validation and
post time includes result expansion, mask and virtual work. Window
statistics are outside post time. Runs overlapped one another and builds
on a shared Xeon Platinum 8573C with four CPUs of quota and 16 GiB. Use the timings for resource planning only.
