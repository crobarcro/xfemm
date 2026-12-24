# Native machine outputs without expanding the mesh

For a user who needs winding and air-gap results after each solution,
**the scalar query took 0.21–1.19 seconds per complete sweep**. Opening
expanded FPProc documents and measuring the same outputs took 5.71–19.77
seconds. Peak process memory fell by about 90 MiB coarse and 226 MiB
dense. All 64 pairs of operating points gave exactly the same torque,
both force components and phase currents.

[Run summaries](native-outputs-summary.csv) · [All points](native-outputs.csv) ·
[C++ usage](../native-instanced-results.md#scalar-machine-outputs) ·
[Reproduction](#reproduction)

## What was compared

Both paths start with the same recovered native nonlinear solution.
The control opens `FPProc::OpenNativeDocument`, expands nodes and
elements and builds the usual post-processing caches. It calls
`gapDCTorqueIntegral`, `gapDCForceIntegral`, `GetFluxLinkage` and
`GetVoltageDrop` and reads the three original currents. The moving
case also scans all nonlinear steel elements for peak flux density.

The alternative reads solver-order potential through the logical
node mapping. It repositions the air-gap quadrature with the solved
angles, maps just those quadrature references to solver rows and
applies FPProc's harmonic and stress calculations. A single pass
through the logical elements accumulates physical winding areas and
integrals of A. The moving case evaluates steel B during this pass.
No node array, element array, smoothing data or adjacency is created
by the new query. Scratch scales with the labels, materials and
air-gap samples and harmonics. Existing full field vectors, including
the coordinates returned by the session, remain part of the solve.

These are the [same two workloads](local-replay.md#inputs-and-controls)
used for local elimination. Each run uses template ordering, H1 and H2,
packed assembly, exact Newton, local METIS LDL and sparse Gram updates,
and the AMD interface. Only the output path changes within a pair.

* **Concentric** has six points with 1117 steel, rotation, high and
  asymmetric currents, then zero current. The last five solves use
  the previous field. There were 48 coarse and 51 dense Newton steps.
* **Eccentric** has nine positions over 30°, with a stator-fixed
  50 µm offset, 50 µm rotating ovality, validated annealed carbon steel
  and bonded magnets. Each move starts cold. An invalid movement after
  point nine must preserve the field and outputs. The warm repeat
  requires no new factor. There were 71 coarse and 70 dense steps.

## Measurements

Times are seconds. We ran the methods in separate processes in both
orders, keeping the operating points in their original order. Each
cell gives the arithmetic mean of two measurements, except RSS which
is the higher process maximum in MiB. Ratios divide means.

| Ring | Post-processing, FPProc → native | Post speedup | Total, FPProc → native | Observed saving | Peak RSS, FPProc → native |
|---|---:|---:|---:|---:|---:|
| Coarse concentric | 5.712 → 0.208 | 27.4× | 30.27 → 23.95 | 20.9% | 283.2 → 193.6 |
| Coarse eccentric | 9.257 → 0.564 | 16.4× | 52.17 → 38.17 | 26.8% | 292.8 → 203.5 |
| Dense concentric | 14.020 → 0.334 | 41.9× | 70.94 → 52.13 | 26.5% | 586.8 → 361.3 |
| Dense eccentric | 19.767 → 1.190 | 16.6× | 106.21 → 87.66 | 17.5% | 584.9 → 358.9 |

Coarse has 101,784 nodes and 200,616 triangles, dense 240,906 nodes
and 478,500 triangles. Both paths used identical triangulations, six
rotor and 36 stator tiles. Stored mesh bytes were unchanged. The
concentric meshes stored 1,133,894 and 2,256,022 bytes, respectively.
The moving meshes stored 1,135,142 and 2,257,270 bytes.

### How much time did the output change save?

The output clock directly measures the improvement. Overall time
also varies with CPU availability. The two passes both favoured the
new path on every workload, but the solve clock moved even though
the fields and Newton trajectories were identical.

| Ring | FPProc totals, forward / reverse | Native totals, forward / reverse | Mean solve, FPProc / native | Post seconds saved | Post saving as % of control total |
|---|---:|---:|---:|---:|---:|
| Coarse concentric | 36.11 / 24.43 | 27.52 / 20.38 | 24.32 / 23.52 | 5.50 | 18.2% |
| Coarse eccentric | 62.18 / 42.16 | 39.54 / 36.79 | 37.66 / 33.03 | 8.69 | 16.7% |
| Dense concentric | 75.18 / 66.70 | 52.49 / 51.77 | 56.37 / 51.27 | 13.69 | 19.3% |
| Dense eccentric | 114.19 / 98.22 | 87.25 / 88.07 | 71.14 / 71.91 | 18.58 | 17.5% |

For planning, **about 17–19% of total time** is a better estimate of
the contribution from post-processing alone. The final column divides
the difference in measured post times by the original total, holding
all other work fixed. It is an attribution estimate. The corresponding
observed timings are in the first table.

The total clock includes mesh preparation, position and excitation
edits, validation, solving, recovery and the requested physical outputs.
It excludes binary export and the rejection and repeat checks.
Concentric timings stop before destroying the per-point FPProc object.
Motion timings include its destruction. The concentric benchmark calls
`diagnostics(true)` outside the timing window to estimate expanded
mesh storage. That diagnostic temporarily counts edges in a set and
is identical on both paths. RSS includes all process activity,
including exports, diagnostics and the rejected movement. The RSS
difference does not measure an individual allocation.

## Verification

The 16 processes produced 128 point records including four pairs of
warm repeats. Within each workload and resolution the exported nodal
coordinates and potentials were byte-identical across both methods and
both orders. Each matched the prior [local solver](local-live.csv)
field export. We also compared the new expanded control with all 64
archived Gram records. Its torque, forces, phase currents, linkage,
voltages and applicable steel peaks were unchanged. This matters
because the new query shares the FPProc harmonic and fill kernels.
This comparison checks the mapping, integration and state used by the
new path. It is not an independent physical validation of the shared
air-gap model.

| Largest absolute difference vs expanded FPProc | Linkage, Wb-turn | Voltage, V | Peak steel B, T |
|---|---:|---:|---:|
| Coarse concentric | 1.31e−15 | 2.28e−12 | Not requested |
| Coarse eccentric | 1.61e−15 | 2.28e−12 | 9.23e−13 |
| Dense concentric | 2.51e−15 | 4.55e−13 | Not requested |
| Dense eccentric | 4.39e−15 | 4.55e−13 | 1.07e−12 |

Force and torque differences were zero on every row, including eccentric
cases with force components above 13 N. The runner applies the existing
field and circuit checks, then requires exact current and load agreement,
linkage within 1e−10 Wb-turn, voltage within 1e−9 V and peak B within
1e−10 T. All existing residual and recovery checks remain in force.

The session materialization counter alone cannot detect FPProc
expansion. The separate backend counter recorded **zero expansions**
for every direct run and 68 calls in the controls. Each eccentric
control opens one more document after rejecting the move. The scalar
path also recomputes the outputs after rejection without opening a
document.

## Recommendation and limits

Use the C++ query for repeated DC full-ring evaluations where the
listed outputs suffice. Continue using expanded FPProc for plots,
arbitrary point queries, block integrals, energy and general circuit
handling. This study covered series labels and periodic full-ring
loads. The [sector follow-up](sector-outputs.md) checks periodic and
antiperiodic cuts and adds optional winding forces. Parallel windings,
AC and axisymmetry remain outside this query. The
[session bindings](../native-session-options.md#optional-direct-solves-and-scalar-outputs)
now expose these scalars in Python, MATLAB and Octave.
Solver defaults and the regular FPProc entry points are unchanged.

The remaining output clock is below 1.5% of each measured total.
Optimising these reductions further has little scope on this machine.
For the next solver investigation, split private extraction, factor,
Gram and interface insertion costs on the dense mesh and measure the
effect of different tile orderings. Keep application-level concurrency
under the caller's control.

## Reproduction

Timed code and runner are at `0ec9bd6f9b9f06235267ef38f68c795e6117845c`
on top of the local-elimination study. The diagnostic expansion
counter was subsequently made atomic for concurrent read-only queries.
Follow the [build and BLAS
setup](newton-amd.md#reproduction) with CHOLMOD Partition support.
The Release build used GCC 14.2, Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, complex PETSc 3.22.5,
SuiteSparse 7.10.1 with CHOLMOD 5.3.1, METIS 5.1.0 and single-threaded
OpenBLAS 0.3.29. The shared Xeon Platinum 8573C host had four CPUs of
quota and 16 GiB RAM. The timed processes used one local worker with
the legacy backend. The scalar query itself has no CHOLMOD dependency.
The [linked solver caveat](newton-amd.md#opt-in-from-c) still applies
to the benchmark configuration.

Run from the repository root with a fresh scratch directory. The
checked-in machine recipe, Python 3, NumPy, SciPy and GNU time suffice
after building. RNFoundry and historical result banks are unnecessary.

```sh
cmake --build build-amd -j3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for solver in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$solver ctest --test-dir build-amd --output-on-failure \
    -R '^(native_static2d|analysis_session_machine|fpproc_inmemory_circuit)$'
done
python3 -B docs/benchmarks/history/test_history.py
work=$(mktemp -d)
python3 -B docs/benchmarks/history/native_outputs.py "$work"
python3 -B docs/benchmarks/history/native_outputs.py "$work" --report-only
```

Each process has a 70-minute limit and a 5 GiB RSS acceptance check.
Use `--output DIR` for an existing destination outside the checkout.
Each run records the fixture SHA-256 in the point file and the SHA-256
of the coordinate and field export in the summary.
