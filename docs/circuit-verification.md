# Full-ring electrical validation

The Full-ring circuits workflow runs daily at 02:37 UTC, on manual dispatch
and on PRs editing its workflow file. The routine PR suite keeps the smaller
sector and analytical tests. A full sweep uses three isolated Ubuntu jobs,
with at most two active concurrently. Each job runs one comparison at a time,
using one PETSc process and one BLAS thread.

| Case | CTest | Reference |
| --- | --- | --- |
| Electrical | circuit_full_electrical | Open-circuit samples at 0°, 5°, 10° and 60°, then a single phase and an unbalanced drive |
| Balanced | circuit_full_balanced | Zero, light, loaded and saturation states at 5°, then reversed excitation with a phase change at 12.5° |
| Independent | native_machine_g5_8_independent_full | Separately drawn and meshed full annulus, including independent slot reversal |

The electrical and balanced cases compare materialised and native solutions
on the same mesh. The native solver uses template ordering and GAMG.
The optimised tests request a PETSc relative tolerance of 1e-12 to resolve
near-zero resultant forces. They allow up to 4,000 Krylov iterations per
linear solve and report convergence reasons for diagnosis.
Both public postprocessors must reproduce the phase identity, applied current
and linkage, and agree on voltage. The independent comparison uses the
existing G5.8 mesh controls and tolerances, including coil integrals and
circuit linkage. Its CTest fixture prepares the reference automatically.

The original winding places opposite sides of each phase in the same slot.
Its open-circuit linkage is dominated by cancellation. Only the electrical
case applies a full-pitch test winding in memory. Both layers share the
same sign, alternating every slot, and the return is three slots away.
The balanced and independent cases retain the original winding.

The electrical case checks sign-reversed cyclic phase symmetry after one stator pitch and the 60° mechanical period of the six rotor tiles.
The reported open-circuit EMF per rad/s is a centred estimate of
−dλ/dθ at 5° mechanical, using the 0° and 10° samples. This is a regression
diagnostic. A harmonic spectrum requires finer sampling.

## Reproduce a job

Install complex PETSc and its MPI compiler wrapper, then run from the repository root.

```sh
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=mpicxx \
    -DXFEMM_USE_PETSc=ON -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build --target native_machine_g5_5_test -j2
export XFEMM_SOLVER_BACKEND=petsc OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/usr/bin/time -v ctest --test-dir build --no-tests=error -R '^circuit_full_electrical$' -V
```

Substitute any one test name from the table. The workflow limits each test
invocation to 70 minutes and the job including provisioning to 90 minutes.
It fails if peak resident memory reaches 5 GiB. GNU time measures the largest
process RSS, not aggregate runner memory. The test log and resource file
are retained for 14 days, including on failure.
