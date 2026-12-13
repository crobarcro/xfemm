# Full-machine serial solver comparison

[All 52 accepted measurements in CSV format](serial-machine.csv)

For this class of full-ring PETSc solves, prefer GAMG with template ordering.
It cut the eight-point solve total by 45.2% and saved about 36 MiB per
process compared with global CG/ILU(3). Most of the time saving comes
from GAMG. Ordering saved 40 MiB relative to global GAMG, which matters
more than the small difference in total time between the two GAMG runs.
Keep the global option for position-specific workloads and narrow-band
solvers. No default changes are included here.

## Primary comparison

All times are seconds for one cold solve per cell. Angles are mechanical.
Currents are instantaneous and balanced. At 0° and 5° the phase vector
was (1, −½, −½) times the peak current. At 12.5° it was (0, √3/2, −√3/2)
times peak. Consequently this is a workload comparison, not a controlled
measurement of the physical effect of rotor angle at constant current.

| Angle | Peak A | I · global ILU | T · template ILU | M · global GAMG | G · template GAMG |
|---:|---:|---:|---:|---:|---:|
| 0° | 0 | 62.05 | 43.96 | 33.06 | 36.70 |
| 0° | 1.25 | 69.62 | 46.43 | 34.84 | 37.85 |
| 5° | 0 | 63.44 | 46.02 | 39.24 | 36.17 |
| 5° | 1.25 | 67.86 | 46.93 | 40.13 | 37.09 |
| 5° | 5 | 74.74 | 54.23 | 42.19 | 37.32 |
| 12.5° | 0 | 67.72 | 48.22 | 39.28 | 40.04 |
| 12.5° | 1.25 | 69.26 | 45.29 | 38.37 | 37.36 |
| 12.5° | 5 | 76.94 | 52.30 | 40.26 | 39.97 |
| **Total s** | | **551.64** | **383.38** | **307.38** | **302.49** |
| Median s | | 68.56 | 46.68 | 39.26 | 37.34 |
| Total CG iterations | | 28,411 | 19,361 | 5,213 | 5,132 |
| Median peak RSS, MiB | | 355.0 | 300.1 | 359.8 | 319.3 |

Series 1 rotated the four configurations in a balanced order. Each occupied
each run position twice. Series 2 repeated M and G in reverse order at
0°/0 A, 5°/1.25 A, 5°/5 A and 12.5°/5 A. The faster ordering stayed the
same in each pair. M won at 0°, G won at 5°, and the difference at
12.5°/5 A was under 0.3 s both times. CG iteration counts reproduced
exactly in all eight repeats. The 1.6% total time advantage of G over M
in series 1 is too small to claim a universal speed advantage.

## Assembly options

Series 3 used template GAMG at 5°/1.25 A, 0°/0 A and 12.5°/5 A.
S adds H1 stiffness caching and B adds H2 volume batching.

| Variant | Three solves (s) | Volume portion (s) | Median peak RSS (MiB) |
|---|---:|---:|---:|
| G | 113.07 | 7.67 | 319.3 |
| GS | 114.14 | 7.59 | 325.3 |
| GB | 112.91 | 6.84 | 343.6 |
| GSB | 113.80 | 6.70 | 347.9 |

Keep both opt-in. Together they saved 0.97 s in volume assembly but
added 28.6 MiB and did not shorten the total. H3 persistence was disabled
throughout to keep meshing identical. It requires a user-selected file
and remains a separate workflow choice.

## Protocol and limits

The RNFoundry 12-pole, 36-slot nonlinear permanent-magnet model used
42 placements, 240,906 nodes and 478,500 elements. The test integrated
xfemm PRs #96–104 over 8b0bb43, with cfemm tree
`cec9cb75e85afc8ffedc0249a8deefe75c2cef20`. The machine was generated
with the H6 helper and RNFoundry c3ed9261. Four stator y coordinates
differed from the repository recipe by less than 1e-18 m.
The newer circuit postprocessing change in #105 was outside this build.

Tangle Release, PETSc 3.22 complex, AMD EPYC 9V74 virtual machine.
Each process used one thread pinned to vCPU 4. The controller ran on
vCPU 0. No other benchmark, build or test ran in parallel. CPU time
was at least 99.67% of wall time in the guest, with no cgroup throttling
and at most 0.325% run-queue wait. The physical host was shared. Linux
reported 3.26–7.25% steal time (median 4.81%). Guest process time can
include that loss. Times are unadjusted.

The retry criteria were any cgroup throttling, at least 0.5% run-queue
delay or other observed busy time, process CPU at or below 98.5% of
wall time, or at least 8% steal time. One attempt was excluded, case 5
variant T at 12.5°/0 A. Its 48.815 s included 4.27 s of steal (8.75%).
The immediate rerun took 48.22 s. The preliminary instrumentation
check was excluded from all comparisons.

The native benchmark measured session.solve() only. The counters bracketed
that call using the process clock, /proc/thread-self/schedstat, /proc/stat
and cgroup cpu.stat. Peak RSS was read before expanding the solution
for validation. After timing, the machine harness's circuit postprocessor
computed flux linkage, DC air-gap torque and B for every element in
logical element order. The CSV compares each variant with I at the same
point. Across all accepted runs, the largest vector B difference was
2.06 µT, largest element RMS difference 0.295 µT, largest absolute torque
difference 1.31e-7 N·m or less and largest phase linkage difference below
1.14e-9 Wb. These are same-mesh consistency checks. Independent
experimental accuracy, other machines, the legacy backend, and warm
position sweeps require separate evidence.

## Repeating the timings

Use the integrated branch with the above options available. Run the
following from the xfemm root with an otherwise idle worker. The code
uses the repository recipe, sets the instantaneous currents from the CSV,
and starts a new process per row in measurement order. Postprocessing
and scheduler instrumentation are outside the stock benchmark.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export XFEMM_SOLVER_BACKEND=petsc PETSC_OPTIONS=-ksp_converged_reason
taskset -c 0 python3 - <<'PY'
import csv, json, pathlib, subprocess, tempfile
source = pathlib.Path('mfemm/testing/radial_machine/data/radial_machine_tiled.json')
model = json.loads(source.read_text())
for i, y in [(27, 0.003477958194461249), (54, 0.006876595505179902),
             (67, 0.004894751659778547), (70, 0.004328843370176919)]:
    model['tiles'][1]['geometry']['nodes'][i]['y'] = y
with tempfile.TemporaryDirectory() as tmp, open('docs/benchmarks/serial-machine.csv') as f:
    path = pathlib.Path(tmp) / 'point.json'
    for row in csv.DictReader(f):
        for circuit, key in zip(model['circuits'], ['ia_A', 'ib_A', 'ic_A']):
            circuit['amps'] = [float(row[key]), 0]
        path.write_text(json.dumps(model))
        v = row['variant']
        args = ['taskset', '-c', '4', 'cfemm/bin/instanced_solver_benchmark',
                '--method', 'native', '--tiled', str(path), '--repeats', '1',
                '--position', row['angle_deg'], '0',
                '--stiffness-cache', 'on' if 'S' in v else 'off']
        if v[0] in 'TG':
            args.append('--template-ordering')
        if v[0] in 'MG':
            args.append('--multigrid')
        if 'B' in v:
            args.append('--batch-volume')
        print(row['case'], v, row['series'], flush=True)
        subprocess.run(args, check=True)
PY
```
