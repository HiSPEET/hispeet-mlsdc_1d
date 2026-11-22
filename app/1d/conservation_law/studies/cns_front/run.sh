#!/usr/bin/env bash
set -euo pipefail

dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
solver=${SOLVER_EXECUTABLE:-${dir}/../../../../../build/app/1d/conservation_law/conservation_law_ml}
[[ -x "$solver" ]] || { echo "Set SOLVER_EXECUTABLE to conservation_law_ml" >&2; exit 1; }
solver=$(cd -- "$(dirname -- "$solver")" && pwd)/$(basename -- "$solver")
repetitions=${REPETITIONS:-5}
[[ $repetitions =~ ^[1-9][0-9]*$ ]] || { echo "REPETITIONS must be positive" >&2; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if (( $# == 0 )); then
  set -- space time adaptive
fi
for group in "$@"; do
  case "$group" in
    space|time) count=1 ;;
    adaptive) count=$repetitions ;;
    *) echo "Unknown group: $group (use space, time, or adaptive)" >&2; exit 1 ;;
  esac
  for prm in "$dir/$group/"*.prm; do
    name=$(basename -- "$prm" .prm)
    result=$dir/results/$group/$name
    for (( repeat=1; repeat<=count; repeat++ )); do
      echo "Running $group/$name ($repeat/$count)"
      mkdir -p "$result/repeat_$repeat"
      cp "$prm" "$result/repeat_$repeat/case.prm"
      (
        cd -- "$result/repeat_$repeat"
        if ! "$solver" case > run.log 2>&1 || ! grep -q '^[[:space:]]*t_run[[:space:]]*=' run.log; then
          echo "Solver failed or stopped early: $PWD/run.log" >&2; exit 1
        fi
      )
    done
    printf '%s\n' "$count" > "$result/repetitions.txt"
  done
done
