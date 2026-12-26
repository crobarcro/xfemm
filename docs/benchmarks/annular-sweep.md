# Full-ring displacement and rotation experiments

[Session guide](../annular-motion.md) · [mapped weak form and analytical checks](mapped-strip.md) ·
[targeted air-gap refinement](targeted-gap.md) ·
[driver](annular_sweep.py) · [per-position measurements](annular-sweep.csv)

## What can be used now?

For stationary pull, prepare the full tiled model once, replace its circular
traces by connected air and prescribe absolute positions from the original
geometry. This works with independent magnetic unknowns everywhere on
the ring. A 95% displacement is geometrically possible here. **Mesh
quality alone does not establish force accuracy.** At 95% the coarse
tiled result underestimates the independently remeshed linear pull by
10.4%. With finer arcs and gap resolution on both meshes the difference
falls to 1.09%. A [follow-up sizing study](targeted-gap.md) obtains
0.91% difference at 143,130 nodes using a different bulk mesh
and explicit local refinement. The small transverse force and small torque still change
sign between discretisations. Do not infer a reliable bearing load,
derivative or vibration spectrum from a single passing placement.

## Machine, loads and references

The checked-in 12-pole, 36-slot, 360° machine has six rotor tiles and
36 stator tiles. The 56.5 mm rotor face and 58.5 mm bore give a 2 mm
nominal radial clearance. For a positive stator-frame x displacement
report Fx along the offset and Fy transverse to it. The origin moment is
$M_O$ and the rotor centre moment is $M_C=M_O-d_x F_y+d_y F_x$.
Retain signed loads and report absolute errors for small components. A percentage
relative to a numerical zero is meaningless.

The coarse templates use 15° minimum angle, the fixture's 0.5° trace
spacing and the existing 1.428125 mm default size with the maximum
area control enabled. Three layers connect the traces. The refined
templates use the J7 controls of 0.125° arcs, 0.4 mm local area-equivalent
diameter and 0.125 mm stator air diameter with five connecting layers.
The linear cases use the original magnet and both 1117 Steel records
linearised at relative permeability 1777. Prescribe (1.25, −0.625, −0.625)
A. The nonlinear cases use (5, −2.5, −2.5) A, the 29-point carbon steel
forgings curve and a bonded NdFeB 10 MGOe magnet from the two verified
material libraries. Check the accepted field peak and, for native
solves, the Newton trial peak too. Flag values outside the tabulation
even if the solver converges. FPProc opens an in-memory expanded result
for both paths. Select the moving magnets and iron together and rebuild
the weighted stress mask. Integrate energy and coenergy over all regions.

The independent path reads the conventional full drawing. Move rotor
endpoints, labels and the shaft hole, rotate about the rotor centre,
translate in stator axes, remove the AGE and fill its hole with air.
Translate the auxiliary circular contours by their interpolated share
of the offset to avoid collisions. These are still explicit circular
arcs. No tiled connectivity, angular pairing, weld, template node
or displaced element enters the redraw. Tangle generates a fresh
unstructured mesh each time. The fine redraw starts from the G5.8
prepared drawing. Both redraws are discretisations with error.
The coarse/redraw meshes and refined/redraw meshes have different node
counts and local refinement. Their elapsed times **cannot** give a
like-for-like speedup. Compare warm and cold on identical tiled meshes.

## Three different envelopes

* **Physical clearance.** At 0, 5, 10, 25, 45, 75, 90 and 95% the
  circular clearances are 2, 1.9, 1.8, 1.5, 1.1, 0.5, 0.2 and 0.1 mm.
  For noncircular geometry compute the closest surface distance separately.
* **Interface feasibility.** In the integer-percent screen the original
  circular band accepts 0 through 33% and rejects 34 through 96% for
  insufficient collar clearance. The physical clearance at 34% is
  still 1.32 mm. The limit here is the chosen layout.
* **Deformed mesh.** Translate rigidly to 56.501 mm and taper to
  zero at 58.499 mm. This includes air in both body templates as well
  as the connecting strip. The coarse strip passes placement at every
  integer from 0 to 96%. At 95% there are 98 µm left in the collar.
  The minimum area ratio is 0.04823 and minimum angle 1.130°. At 96%
  those fall to 0.03821 and 0.902°. The refined 95% values are 0.04819
  and 1.585°. These are observations under the general displacement
  defaults. None of them relax the previous [J7](static-offset.md)
  acceptance limits of 15°, 0.5 and 0.4 mm for its smaller offsets.

## Force versus displacement

All values below are signed Fx in newtons. Independent redraws use
their own meshes at each position. The warm path starts from zero
displacement. Percentages refer to displacement divided by nominal
gap. The nonlinear columns include excursions beyond the material data.

| % | Linear strip | Redraw | Refined strip | Refined redraw | Nonlinear strip | Nonlinear redraw |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.00 | 0.58 | 0.00 | 0.04 | 0.00 | 0.14 |
| 5 | 91.79 | 92.81 | 92.68 | 92.67 | 25.44 | 25.70 |
| 10 | 183.71 | 185.86 | 185.52 | 185.57 | 50.94 | 51.50 |
| 25 | 461.72 | 465.98 | 466.71 | 466.81 | 128.19 | 129.30 |
| 45 | 842.40 | 852.90 | 854.41 | 854.93 | 234.76 | 237.51 |
| 75 | 1439.35 | 1488.05 | 1489.26 | 1493.32 | 405.74 | 418.57 |
| 90 | 1713.29 | 1843.28 | 1840.78 | 1853.29 | 488.09 | 523.22 |
| 95 | 1764.61 | 1969.64 | 1959.23 | 1980.73 | 505.14 | 561.52 |

![Force against displacement and percentage difference from the two independent redraws](annular-sweep.png)

The [plot](annular_plot.py) uses a logarithmic scale for relative
differences and omits zero displacement on that axis. Regenerate with
`python3 docs/benchmarks/annular_plot.py` after collecting the CSV.
Matplotlib is needed only for the figure.

For this linear excitation, refined Fx agrees to within 0.1% at the
four nonzero offsets through 45%. Differences grow to 0.27%, 0.68%
and 1.09% at the last three positions. At 95%, refined Fy is +1.075
versus −0.221 N and shaft torque is +0.05224 versus −0.00647 Nm.
That sign uncertainty matters in a mechanical model. Even with a
monotone pull, the final secant slope between 90 and 95% is 0.513
MN/m on the coarse strip and 1.185 MN/m on the refined strip. The
corresponding redraws give 1.264 and 1.274 MN/m. Fit stiffness only
after checking both mesh and step-size sensitivity. A smooth curve
can have a biased derivative.

Maximum absolute strip versus redraw differences over the eight poses
are below. The CSV includes both reference centres and all three phase
linkages. Energy includes the magnets and the air gap.

| Excitation | Fx N | Fy N | Shaft Nm | Phase 1 Wb-turn | Energy J | Coenergy J |
|---|---:|---:|---:|---:|---:|---:|
| Linear | 205.03 | 1.2901 | 0.04082 | 0.00024030 | 0.14538 | 0.14583 |
| Linear refined | 21.50 | 1.2955 | 0.05872 | 0.00003827 | 0.00707 | 0.00713 |
| Nonlinear | 56.39 | 0.3566 | 0.01345 | 0.00088017 | 0.03385 | 0.04036 |

### Nonlinear material range

The maximum tabulated steel induction is 2.4130442 T. The ordinary
bonded-magnet warm path stays inside it. In the independent redraws,
the accepted peak reaches 2.425 T at 10%, 2.560 T at 45%, 2.631 T at
75%, 2.683 T at 90% and 2.644 T at 95%. The discrete peak is sensitive
to corner refinement. Thus the 505.14 and 561.52 N values at 95% are
diagnostic results with a material-range problem. The independent run
took 2456.99 s, including 239.98 s of meshing, 2029.75 s solving and
184.57 s postprocessing, with a 451 MiB peak. Do not extrapolate the
steel table to claim agreement.

A separate control replaces the magnet with library Ceramic 5. At 95%
the coarse results are 167.42 N and 186.68 N. A direct cold solve reaches
5.196 T during iteration. Continuation reduces the largest measured
trial over all eight positions to 2.221 T. However, Ceramic 5 also has
its own nonlinear magnet curve ending at 0.39151 T. The scalar peak
over all isotropic materials cannot establish that the magnet stayed
inside its own table. The refined strip gives 185.67 N at 95%, versus
187.63 N on the refined redraw. The eight-position refined Gram
sequence took 3679.62 s and 2418 MiB peak RSS. It retained the
ordering with seven seeds and no retry, recording 44 symbolic builds,
1,805 symbolic hits and 1,849 fresh numerical builds. These cases are
exploratory. The CSV uses
`unknown` when the combined maximum cannot settle that question.

#### Is the error caused by extrapolation?

A sensitivity control halves the coercive field of the linear bonded
magnet to 222,817 A/m and keeps the 5 A drive, magnet permeability,
validated nonlinear steel, positions and all geometric settings fixed.
This is a synthetic half-strength source. It is not a library magnet
grade or a test of severe saturation. The maximum of the final and
intermediate isotropic fields is 1.311 T on the coarse strip and
1.826 T on the fresh redraws. Both stay inside the steel table. The
coarse radial force bias at 95% persists within this range.

| % | Coarse strip Fx (N) | Redraw Fx (N) | Absolute difference (%) |
|---:|---:|---:|---:|
| 0 | 0.000 | 0.039 | — |
| 5 | 6.352 | 6.420 | 1.06 |
| 10 | 12.716 | 12.861 | 1.12 |
| 25 | 32.005 | 32.286 | 0.87 |
| 45 | 58.627 | 59.318 | 1.17 |
| 75 | 101.399 | 104.616 | 3.08 |
| 90 | 122.054 | 130.864 | 6.73 |
| 95 | 126.350 | 140.475 | 10.06 |

The largest absolute differences were 14.126 N in Fx, 0.094 N in Fy,
0.00411 Nm about the shaft, 0.000879 Wb-turn in phase 1 linkage,
0.00595 J in energy and 0.01251 J in coenergy. The eight-pose Gram
sweep took 269.89 s including 201.92 s solving with seven warm starts.
Peak RSS was 317 MiB. The independent redraws took 1034.37 s including
816.32 s solving with 472 MiB peak RSS. Both performed 48 assemblies.
The solvers, mesh sizes and starting fields differ. A single refined
cold Gram point at 95% took 618.00 s and 2415 MiB, with 542.10 s in
linear algebra. The independent refined redraw took 348.18 s and 840 MiB. Choosing Gram or a fine
full-field solver from coarse results alone can be misleading.

At that refined 95% point the two results stay within the steel table
throughout, with trial maxima of 1.3874 and 1.7685 T. Fx is 139.720
versus 141.224 N, a 1.065% difference. Fy is +0.0851 versus −0.0064 N
and shaft moment is +0.00087 versus −0.00357 Nm. Refinement has a
similar effect here and in the linear case. This validates the comparison
for a moderate nonlinear load. A strongly saturated machine needs data
covering the full local field range.

### Can an ordinary circular sliding band fit?

The original band fails the geometric test much earlier. Moving both
traces to radii 58.44 and 58.47 mm leaves 38 µm of usable moving collar,
a 30 µm band and 30 µm of stationary air at 95%. At 0.04° pitch
there are 9,000 columns, roughly 41 µm apart. The circular formulation
then fits even at 95%, without modifying any solid. These forces are
from the circular harmonic output. The strip and redraw use weighted
stress. The comparison therefore includes recovery differences.

| 95% linear | Nodes | Min angle | Min area ratio | Fx N | Fy N | Origin Nm |
|---|---:|---:|---:|---:|---:|---:|
| Shifted band | 129,246 | 0.259° | 0.01662 | 1830.44 | −6.27 | 0.0372 |
| Finer adjacent regions | 160,170 | 0.288° | 0.01387 | 1880.99 | −0.53 | 0.1036 |
| Refined redraw | 274,175 | — | — | 1980.73 | −0.22 | −0.0069 |

The two band results fall 7.6% and 5.0% short of the refined redraw.
A geometrically feasible band still has a severe mesh-resolution
requirement. Redistributing deformation through the gap has a larger
margin. A further alternative is to keep both meshed bodies rigid,
locally remesh just the air to a size proportional to local clearance
and transfer only compatible body unknowns. This would need new
interface topology checks, reordering and a noise study for every
reconnection. No timing or accuracy credit is assigned to this proposal.

## Fixed-current virtual work

The coarse 95% linear result gives a useful diagnostic of numerical
noise. Differentiate coenergy by centred x and y perturbations at
unchanged currents. Keep the same topology, selection and magnet frames.
The [metric derivative](mapped-strip.md#load-recovery-and-independent-checks)
is computed directly from the air field. Positive x points toward the
closest tooth.

| Method | Fx (N) | Fy (N) |
|---|---:|---:|
| Weighted stress | 1764.61170 | 0.78874 |
| Metric derivative | 1756.77437 | 0.14010 |
| Coenergy, ±10 µm | 1756.59014 | 0.14026 |
| Coenergy, ±5 µm | 1756.72849 | 0.14014 |

The two centred derivatives approach the element calculation. The
weighted stress difference of 7.84 N on x is much smaller than the
205 N coarse redraw discrepancy. The 0.65 N difference on y is material
relative to that component. At the refined 95% point the weighted and
metric x forces are 1959.23 and 1944.01 N. Refinement of the strip
alone cannot certify the magnet edges, slot tips or auxiliary air regions.

## Resolving the last 100 µm of motion

The `close-warm` and `close-redraw` cases repeat the refined linear
comparison every 20 µm, from 200 down to 100 µm physical clearance.
The persistent case starts cold at 90%. Its endpoint forces match the
longer-step sequence within 1e−7 N. The six-pose processes took 584.56
and 661.91 s respectively with 790 and 848 MiB peak RSS.

| Offset | Strip Fx N | Redraw Fx N | Strip Fy N | Redraw Fy N | Strip work Fx N | Strip work Fy N |
|---:|---:|---:|---:|---:|---:|---:|
| 90% | 1840.776 | 1853.288 | −0.394 | −0.036 | 1832.871 | −0.289 |
| 91% | 1864.855 | 1879.536 | −0.210 | −0.224 | 1856.051 | −0.305 |
| 92% | 1888.741 | 1904.623 | −0.061 | −0.328 | 1878.964 | −0.319 |
| 93% | 1912.363 | 1929.495 | +0.088 | −0.207 | 1901.457 | −0.332 |
| 94% | 1936.395 | 1955.246 | +0.837 | −0.132 | 1923.280 | −0.343 |
| 95% | 1959.231 | 1980.726 | +1.075 | −0.221 | 1944.014 | −0.352 |

Successive weighted stress Fx slopes span 1.142–1.204 MN/m on the
strip and 1.244–1.312 MN/m on the independent redraws. The strip
metric derivative gives slopes falling from 1.159 to 1.037 MN/m.
Coenergy differences divided by 20 µm agree with the mean of the
endpoint metric forces to within 0.116 N on every interval. The
persistent mesh helps control one source of noise. It does not remove
discretisation error from the tangent stiffness. The apparent change
of transverse force by 0.749 N between 93 and 94% needs special care.

### Is the variation in the field or in weighted stress recovery?

FPProc's default mask solves for regional weights and thresholds the
result at 0.5. The `mask-warm` and `mask-redraw` experiments solve the
same problems again. At each position they apply **two masks to the
same magnetic field**. The second uses the same regional weighting
without thresholding. The test uses the two default branches in
[MakeMask](../../cfemm/fpproc/makemask.cpp), selected by the internal
values 0 and 5. It requires every continuous weight thresholded at 0.5
to reproduce the corresponding default bit exactly. The collector also
checks the original force, shaft torque and coenergy against the previous
run. This diagnostic changes no production option.

| Offset | Nodes switching mask bit | Strip continuous Fx N | Strip continuous Fy N | Redraw continuous Fy N |
|---:|---:|---:|---:|---:|
| 90% | — | 1834.054 | +0.963 | +0.210 |
| 91% | 60 | 1857.564 | +0.981 | +0.457 |
| 92% | 88 | 1880.946 | +0.996 | +0.248 |
| 93% | 85 | 1904.116 | +1.010 | +0.274 |
| 94% | 86 | 1926.953 | +1.019 | +0.471 |
| 95% | 80 | 1949.270 | +1.021 | +0.516 |

There is no node correspondence between redraws. The switch counts
refer to consecutive tiled positions only. On the strip from 93 to
94% the absolute Fy change falls from 0.749 N to 0.009 N. The moment
change falls from 0.0479 Nm to 0.00067 Nm. But at 95% the continuous
mask gives +1.021 N compared with −0.352 N from work, and +0.516 N
versus −0.221 N on the two redraw masks. The apparently smoother
series can carry a substantial bias. Keep the existing block integrals
as the RNFoundry control. Compare signed absolute errors and finite
differences against work and refinement before changing load recovery.
No continuous-mask option is exposed to callers.

## What the persistent session reused

All four matched sequences below used 103,902 nodes and 206,292
triangles at the same eight displacements. Each built one ordering.
Warm sequences started cold and used seven initial guesses with zero
cold retries. Times are seconds. Peak RSS includes FPProc, reported in
MiB from the separate process measurements. Linear time is part of solve
time and includes linear algebra for successive nonlinear corrections.

| PETSc path | Linear iterations | Assemblies | Assembly | Linear | Solve | Post | Process | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Linear cold | 704 | 8 | 6.67 | 121.69 | 131.76 | 65.10 | 220.95 | 301 |
| Linear warm | 645 | 8 | 4.58 | 91.90 | 98.83 | 55.41 | 170.93 | 301 |
| Nonlinear cold | 4,016 | 82 | 100.96 | 1134.35 | 1243.43 | 118.10 | 1390.86 | 308 |
| Nonlinear warm | 2,281 | 53 | 53.57 | 486.96 | 545.61 | 79.84 | 651.51 | 311 |

The useful evidence under varying CPU contention is a reduction of 8.4%
in linear iterations, 43.2% in nonlinear runs' linear iterations and
35.4% in nonlinear assemblies. Maximum warm/cold component differences
were 2.77e−9 N and 4.21e−11 N respectively. Maximum rotor-centre moment
differences were 9.74e−11 and 1.27e−12 Nm. A checked initial guess only
changes the starting field. It cannot correct the force bias of a coarse
mesh. The cold nonlinear trials at 75, 90 and 95% reached 2.551, 2.553
and 2.534 T. The accepted fields stayed below 2.327 T. All warm-path
iterations stayed below 2.328 T. The out-of-table cold trials preclude
claiming strict material qualification of those controls.

The exact `newton-gram` control used the same eight nonlinear poses,
postprocessing, mesh and loads. It completed 53 assemblies, seven seeded
solves, one ordering and zero cold retries. It built 43 symbolic patterns
for the 42 tiles and one bridge, then recorded 1,892 symbolic hits and
1,935 numerical builds with zero numerical hits. This includes reuse
within and across solves. There were 7,526,524 H1 stiffness reuses.
The largest force discrepancy from ordinary warm was below 6e−11 N.
Observed solve, post and process times were 474.96, 96.80 and 628.08 s,
with 318 MiB peak RSS. Zero Krylov iterations in this row means direct
interface solves. Use the [existing solver guide](../native-session-options.md)
for build requirements. Keep solver choice explicit.

| State | Dependence and observed behaviour |
|---|---|
| Bodies and connectivity | Generate the compressed templates once. A pure displacement changes only parameters and the checked geometry snapshot. Overlap checks use temporary expanded scratch. Re-pairing can change incidence and ordering. |
| Stiffness and assembly | H1 checks actual welded element metrics. H2 groups compatible contributions within each solve. Neither caches all element matrices across different placements. Air Jacobians, sources, expression origins and circuit areas must follow each accepted configuration. |
| Linear algebra | Preserve the permutation with the same ordering identity. The native PETSc backend creates a system per attempt. GAMG interpolation may be reused within the nonlinear solve. There is no claim of persistent PETSc sparsity allocation or of reusing a complete preconditioner after moving nodes. |
| Subdomain solves | Symbolic data can survive unchanged connectivity. Changes in permeability, geometry or retained coupling require fresh verification of numerical equality. The Gram experiment demonstrates the symbolic benefit and no numerical factor reuse. |
| Initial field | Explicit opt-in on a consecutive checked translation with a clean solved session. Changing the backend, method or ordering, replacing the mesh or changing angle invalidates eligibility. The caller can always ask for cold. |
| Postprocessing | Reopen at the new geometry, reselect the moving body and rebuild the WST mask. Do not reuse a mask from another pose. Native circular gap outputs are inapplicable after conversion. |

### Further measured costs

Totals in seconds for eight offsets or 13 angles. The node ranges and
process memory matter when comparing these different discretisations.
These measurements include concurrent work. The geometry checks and
weighted stress can be substantial even after reducing the solver cost.

| Linear path | Nodes | Mesh | Edit | Assembly | Solve | Post | Process | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Strip warm | 103,902 | 0.64 | 15.11 | 4.58 | 98.83 | 55.41 | 170.93 | 301 |
| Redraw | 134,955–136,607 | 167.63 | — | 20.47 | 353.66 | 97.51 | 619.64 | 432 |
| Refined strip warm | 318,792 | 36.70 | 223.95 | 62.15 | 1001.26 | 479.61 | 1744.94 | 798 |
| Refined redraw | 273,396–274,175 | 652.93 | — | 78.35 | 957.94 | 352.21 | 1965.96 | 854 |
| Angular strip | 103,902 | 4.40 | 81.42 | 35.32 | 538.13 | 211.64 | 838.12 | 301 |
| Angular redraw | 135,295–135,528 | 447.70 | — | 51.82 | 842.14 | 316.79 | 1609.49 | 430 |

For long sweeps first validate the required force and derivative
resolution. Then measure whether restricting overlap tests to changed
regions and extending native output recovery to the stress mask are
worthwhile. Both need independent controls. The same rigid geometry
can carry a different field and the mask itself depends on the air mesh.

## Rotation and sampling

A 13-position coarse linear sequence at 45% eccentricity samples 0
through 30° mechanical every 2.5°. The stator-frame offset remains
(+0.9, 0) mm. Against 13 fresh full drawings, the maximum absolute
differences were 10.563 N in Fx, 0.638 N in Fy and 0.173 Nm in rotor
moment. RMS differences were 9.555 N, 0.340 N and 0.106 Nm. The
maximum relative Fx discrepancy was 1.24%. Peak absolute redraw Fy
was only 0.471 N. The moment discrepancy is significant against a
1.216 Nm peak. The largest differences in coenergy and circuit 1
linkage were 0.08473 J and 0.000239 Wb-turn. Each change of angle
required another ordering in this sequence. There was no body remesh.
The 2.5° sampling happens to span whole column pitches and masks a
problem at fractional pitches.

At 2.74999° and 2.75001°, on opposite sides of a half-pitch, the
coarse connection changed Fx from 855.46 to 857.43 N, Fy from −2.61
to +4.75 N and the shaft moment from −1.883 to −0.447 Nm. Coenergy
jumped by 0.000856 J in just 3.49e−7 rad. **Do not use the re-paired
strip as a continuous mechanical force law.** A small time step can
make a differentiated error much worse. Preserve the fixed angle for
a displacement sweep, or use a verified circular coupling when it fits.

With the refined traces the corresponding switch at 2.81249° and
2.81251° changed shaft moment from −1.00422 to −0.97048 Nm, Fx from
867.490 to 867.507 N and Fy from −0.0394 to +0.0540 N. The coenergy
jump fell to about 5.24 µJ. The angles of these switches differ because
the column pitches differ. At 95% and 5.0625°, the refined strip and
redraw give 2019.81 and 2052.88 N in x, with +0.2403 and −0.0013 Nm
about the shaft. More resolution helps but does not remove the switch.

The [coupled eccentric annulus experiment](conformal-annulus.md)
avoids rematching. On opposite sides of the coarse switch the change
in recovered moment falls to 0.0000133 Nm. This result requires solving
the changed field equations. Simply reinterpreting the old field in
the new coordinates leaves a large step.

## Full-machine language example

The optional [MATLAB and Octave example](annular_session.m) uses the
checked-in rotor label points and the same linear material law as the
main linear experiment. Prepare an input in a scratch directory.
The public tiled-file loader uses its normal mesh sizing. The C++
benchmark also passes explicit mesher options. Compare forces only
after checking mesh settings and convergence.

```bash
mkdir -p runs
python3 - <<'PY'
from pathlib import Path
import json
model = json.loads(Path("mfemm/testing/radial_machine/data/radial_machine_tiled.json").read_text())
model["problem"].update(minAngle=15, precision=1e-12)
assert model["materials"][2]["name"] == "1117 Steel"
del model["materials"][2]["bh"]
Path("runs/linear.json").write_text(json.dumps(model))
PY
```

After rebuilding the session MEX, run the following from the repository
root. The example uses the standard Tangle-enabled build and the native
linear solver. The force selection points and terminal assertions are
specific to this fixture. For another machine use its own interior points
and mechanical acceptance criteria.

```matlab
addpath('mfemm')
mfemm_setup('RunTests',false)
addpath('docs/benchmarks')
r = annular_session('runs/linear.json');
disp([r.Fx])
disp([r.torqueShaft])
```

The [Octave run](annular-session.csv) used legacy packed PCG with the
MEX built after `1376aa8`. The default loader and the C++ benchmark
do not request identical mesh sizing. The measured radial forces were
0, 843.30, 1732.92, 1786.07 and 0 N. All five solves used one ordering.
Iteration counts were 1435, 1553, 1747, 1786 and 1514. The four repeats
used the preceding field. Returning to zero changed either force by
at most 2.01e−9 N. The process took 464.01 s including setup, with
270 MiB peak RSS under concurrent load. This verifies the actual
full-ring caller sequence. Use the refined study to assess the force
error. The full-size example was run locally in Octave. MATLAB CI
uses the small motion fixture.

## Reproduction

Use GCC 14.2 Release, Tangle at
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc`, complex PETSc 3.22.5,
CHOLMOD and METIS. The experiments started from xfemm
`7adf6e827f9cdf3e4f71ed7fca9ffbe11db2a0b2`. The initial stationary
runs used the development implementation before additional annulus
validation and instrumentation. The mapped-work and waveform runs use
the expanded driver in `e4428e4`. The trace exports and additional
refinement controls use the code in `96f783b`. The reduced magnet
controls use `376236b`, which also records isotropic Newton trial
peaks on the independent redraw. The close-spacing measurements
used the same executable. The paired masks use `32a0762`. Rerunning the current driver adds
counters absent from earlier runs. An empty measurement is
unavailable. Resource measurements are individual processes on a shared
Xeon Platinum 8573C with four CPUs of quota and 16 GiB. Multiple
experiments and builds overlapped. Report timings as observations under
contention, without statistical confidence intervals.

| Input | SHA-256 |
|---|---|
| Tiled v1 | `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08` |
| Conventional full drawing | `8e1b9ace13d38c3600ec1527cc5eaafd96c123af7dc399a19fa4c986118c1cd3` |
| Prepared G5.8 drawing | `fec45974bfa8e5ddbecf49d4384f912df051eaf07fbae25c434feccfa9f97b15` |
| Nonlinear JSON | `e4370c53e86cdd147040233fc5ec9d4c59884b970cde91872b772b1979e8067b` |
| Ceramic 5 control | `596052ccc30487e6c4dae5df28431ebf8a5ba925cc056e3ad8e59de58ede97b6` |
| Half-coercivity sensitivity | `a7aa1cf631e2de402046e08267a3738c51aecdb6547f7651000ed8796f6698d8` |
| Linear Octave input | `6ddac52d32bc52a9b6941970ba068b41e27adb9892d668530756c883eff37f81` |

```bash
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON -DXFEMM_USE_PETSc=ON \
  -DXFEMM_ENABLE_NEWTON_CHOLMOD=ON
cmake --build build -j2 --target native_machine_g5_5_test analysis_session_options_test
for b in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$b ctest --test-dir build -R '^analysis_session_options$' --output-on-failure
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 docs/benchmarks/mapped_strip.py
python3 docs/benchmarks/annular_sweep.py runs --build build
python3 docs/benchmarks/annular_sweep.py runs --collect runs/results.csv
```

Use repeated `--case` arguments to select just some experiments, for
example `--case main-cold --case main-warm`. The driver sets 1e−12
precision, CG with GAMG, relative tolerance 1e−12 and 4,000 iterations
on PETSc. It bounds each process to 80 minutes with a 30 second kill
grace and checks peak RSS below 5 GiB. Use GNU time and timeout.
The exact Newton Gram control explicitly selects the legacy backend.
The checked-in CSV comprises 39 processes, 180 solved positions and
194 placement tests, including 63 rejected placements on the original
band. The process time and peak KiB repeat on every row of the same case.
The ordering count is cumulative within each session. The iteration,
assembly and reuse counters belong to the individual solve.
The first mesh time includes template setup and bridge installation.
Assembly and linear times are nested within solve time. Post time
includes expansion, mask generation and integrals. The end-to-end
process time includes startup and teardown. Do not sum nested or
repeated columns.
