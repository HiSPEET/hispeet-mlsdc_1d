#!/usr/bin/env bash
set -euo pipefail

dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
solver=${SOLVER_EXECUTABLE:-$dir/../../conservation_law_ml}
repetitions=${REPETITIONS:-5}
[[ $repetitions =~ ^[1-9][0-9]*$ ]] || { echo "REPETITIONS must be positive" >&2; exit 1; }
[[ -x "$solver" ]] || { echo "Missing solver: $solver" >&2; exit 1; }
solver=$(cd -- "$(dirname -- "$solver")" && pwd)/$(basename -- "$solver")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export LD_LIBRARY_PATH="/home/software/vtk/root/usr/lib64:/home/software/fftw/root/usr/lib64:/usr/lib64/openmpi/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
export LC_ALL=C

if (( $# == 0 )); then
  set -- global_refinement exact_error proposed_error_estimator henderson_estimator
fi
for criterion in "$@"; do
  case "$criterion" in
    global_refinement|exact_error|proposed_error_estimator|henderson_estimator) ;;
    *) echo "Unknown criterion: $criterion" >&2; exit 1 ;;
  esac
  for prm in "$dir/$criterion/"*.prm; do
    name=$(basename -- "$prm" .prm)
    result=$dir/results/$criterion/$name
    for (( repeat=1; repeat<=repetitions; repeat++ )); do
      echo "Running $criterion/$name ($repeat/$repetitions)"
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
