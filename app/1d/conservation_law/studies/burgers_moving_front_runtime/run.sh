#!/usr/bin/env bash
set -euo pipefail

dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
build=$dir/../../../../../build/app/1d/conservation_law
ml_solver=${SOLVER_EXECUTABLE:-$build/conservation_law_ml}
rk_solver=${SOLVER_1L_EXECUTABLE:-$build/conservation_law_1l}
repetitions=${REPETITIONS:-5}
[[ $repetitions =~ ^[1-9][0-9]*$ ]] || { echo "REPETITIONS must be positive" >&2; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if (( $# == 0 )); then
  set -- imex_rk_ars443 sdc_single_level mlsdc_2level_global mlsdc_2level_adaptive mlsdc_3level_adaptive
fi
for method in "$@"; do
  case "$method" in
    imex_rk_ars443) solver=$rk_solver ;;
    sdc_single_level|mlsdc_2level_global|mlsdc_2level_adaptive|mlsdc_3level_adaptive) solver=$ml_solver ;;
    *) echo "Unknown method: $method" >&2; exit 1 ;;
  esac
  [[ -x "$solver" ]] || { echo "Missing solver: $solver" >&2; exit 1; }
  solver=$(cd -- "$(dirname -- "$solver")" && pwd)/$(basename -- "$solver")
  for prm in "$dir/$method/"*.prm; do
    name=$(basename -- "$prm" .prm)
    result=$dir/results/$method/$name
    for (( repeat=1; repeat<=repetitions; repeat++ )); do
      echo "Running $method/$name ($repeat/$repetitions)"
      mkdir -p "$result/repeat_$repeat"
      cp "$prm" "$result/repeat_$repeat/case.prm"
      (
        cd -- "$result/repeat_$repeat"
        if ! "$solver" case > run.log 2>&1 || ! grep -q '^[[:space:]]*t_run[[:space:]]*=' run.log; then
          echo "Solver failed or stopped early: $PWD/run.log" >&2; exit 1
        fi
      )
    done
    printf '%s\n' "$repetitions" > "$result/repetitions.txt"
  done
done
