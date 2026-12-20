#!/usr/bin/env bash
# N6. Run serially from the repository root in a PETSc-enabled Release build.
set -euo pipefail
root=${1:?output directory required}
mkdir -p "$root"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000"
for run in 1 2; do
    variants=(exact gamg packed)
    if [[ $run == 2 ]]; then variants=(packed gamg exact); fi
    for variant in "${variants[@]}"; do
        export XFEMM_SOLVER_BACKEND=legacy
        if [[ $variant == gamg ]]; then export XFEMM_SOLVER_BACKEND=petsc; fi
        out="$root/$run-$variant"
        echo "Running $out"
        "${TIME_BIN:-/usr/bin/time}" -o "$out.time" -f '%e %M' timeout -k 30s 70m \
            cfemm/bin/native_machine_g5_5_test \
            mfemm/testing/radial_machine/data/radial_machine_tiled.json \
            --motion-cost "$variant" "$out.bin" >"$out.log" 2>&1 || {
                tail -10 "$out.log"
                exit 1
            }
        read -r seconds kib < "$out.time"
        echo "$seconds s, $kib KiB"
        test "$kib" -lt 5242880
    done
done
