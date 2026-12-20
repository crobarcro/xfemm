#!/usr/bin/env bash
# Run from the repository root. One independent process per series.
set -eu
root=$1
divisor=$2
run=$3
shift 3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000"
mkdir -p "$root"
sweeps=(loads positions)
flag=--qualify
if [[ $divisor == newton ]]; then
    sweeps=(phase tooth)
    flag=--qualify-newton
fi
for variant in "$@"; do
    path=${variant%-*}
    mode=${variant##*-}
    plan=$path
    export XFEMM_SOLVER_BACKEND=legacy
    extra=()
    ordering=(--template-ordering)
    case $path in
        packed) plan=ordinary ;;
        gamg) plan=ordinary; export XFEMM_SOLVER_BACKEND=petsc; extra=(--multigrid) ;;
        global) plan=ordinary; export XFEMM_SOLVER_BACKEND=petsc; extra=(--multigrid); ordering=() ;;
        tiles-gamg|triples-gamg|hybrid-gamg) plan=${path%-gamg}; export XFEMM_SOLVER_BACKEND=petsc; extra=(--multigrid) ;;
        tiles|triples|implicit|hybrid|lagged-tiles|lagged-triples|short-tiles|short-triples) ;;
        *) exit 2 ;;
    esac
    for sweep in "${sweeps[@]}"; do
        out=$root/$divisor-$run-$variant-$sweep
        size=$divisor
        if [[ $flag == --qualify-newton ]]; then size=6; fi
        "${TIME_BIN:-/usr/bin/time}" -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
            cfemm/bin/instanced_solver_benchmark --method native "${ordering[@]}" \
            --instance-divisor "$size" --stiffness-cache on --batch-volume "${extra[@]}" \
            --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
            "$flag" "$sweep" "$plan" "$mode" "$out.bin" >"$out.log" 2>&1 || {
                tail -3 "$out.log"
                exit 1
            }
        read -r seconds kib < "$out.time"
        test "$kib" -lt 5242880
    done
done
