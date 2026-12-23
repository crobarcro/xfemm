#!/usr/bin/env bash
# From the repository root. No timings from the exporting run enter replay.
set -euo pipefail
root=${1:?output directory required}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 XFEMM_LEGACY_PCG_STORAGE=packed XFEMM_SOLVER_BACKEND=legacy
for mesh in coarse dense; do
    folder="$root/$mesh"
    mkdir -p "$folder"
    python3 -B docs/benchmarks/fixed_motion.py prepare "$folder"
    mode=--fixed-cost
    if [[ $mesh == coarse ]]; then mode=--coarse-fixed-cost; fi
    out="$folder/1-exact"
    "${TIME_BIN:-/usr/bin/time}" -o "$out.time" -f '%e %M' timeout -k 30s 70m \
        cfemm/bin/native_machine_g5_5_test "$folder/stator.json" "$mode" exact "$out.bin" \
        --capture-trace >"$out.log" 2>&1 || { tail -12 "$out.log"; exit 1; }
    sha256sum "$out.bin.trace" "$out.bin"
done
