# Full-ring displacement and rotation experiments

[Session guide](../annular-motion.md) · [mapped weak form and analytical checks](mapped-strip.md) ·
[driver](annular_sweep.py) · [per-position measurements](annular-sweep.csv)

## What can be used now?

For stationary pull, prepare the full tiled model once, replace its circular
traces by connected air and prescribe absolute positions from the original
geometry. This works with independent magnetic unknowns everywhere on
the ring. A 95% displacement is geometrically possible here. **Mesh
quality alone does not establish force accuracy.** At 95% the coarse
tiled result underestimates the independently remeshed linear pull by
10.4%. With finer arcs and gap resolution on both meshes the difference
falls to 1.09%. The small transverse force and small torque still change
sign between discretisations. Do not infer a reliable bearing load,
derivative or vibration spectrum from a single passing placement.

## Machine, loads and references

The checked-in 12-pole, 36-slot, 360° machine has six rotor tiles and
36 stator tiles. The 56.5 mm rotor face and 58.5 mm bore give a 2 mm
nominal radial clearance. For a positive stator-frame x displacement
report Fx along the offset and Fy transverse to it. The origin moment is
$M_O$ and the rotor centre moment is $M_C=M_O-d_x F_y+d_y F_x$.
Keep a signed absolute difference for small components. A percentage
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

## Reproduction

Use GCC 14.2 Release, Tangle at
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc`, complex PETSc 3.22.5,
CHOLMOD and METIS. The experiments started from xfemm
`7adf6e827f9cdf3e4f71ed7fca9ffbe11db2a0b2`. The initial stationary
runs used the development implementation before additional annulus
validation and instrumentation. The mapped-work and waveform runs use
the expanded driver in `e4428e4`. Rerunning the current driver also
records counters absent from earlier runs. An empty measurement is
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
The process time and peak KiB repeat on every row of the same case.
The first mesh time includes template setup and bridge installation.
Assembly and linear times are nested within solve time. Post time
includes expansion, mask generation and integrals. The end-to-end
process time includes startup and teardown. Do not sum nested or
repeated columns.
