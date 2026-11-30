#!/usr/bin/env bash
set -euo pipefail

dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
solver=${SOLVER_EXECUTABLE:-${dir}/../../../../../build/app/1d/conservation_law/test_components_ml}
[[ -x "$solver" ]] || { echo "Set SOLVER_EXECUTABLE to test_components_ml" >&2; exit 1; }
solver=$(cd -- "$(dirname -- "$solver")" && pwd)/$(basename -- "$solver")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if (( $# == 0 )); then
  set -- spatial temporal
fi
for group in "$@"; do
  case "$group" in
    spatial|temporal) ;;
    *) echo "Unknown group: $group (use spatial or temporal)" >&2; exit 1 ;;
  esac
done
for group in "$@"; do
  for prm in "$dir/$group/"*.prm; do
    name=$(basename -- "$prm" .prm)
    sweeps=$(awk '$1 == "n_sweep" {print $3}' "$prm")
    result=$dir/results/$group/$name
    echo "Running $group/$name"
    mkdir -p "$result"
    cp "$prm" "$result/case.prm"
    (
      cd -- "$result"
      if ! "$solver" case > run.log 2>&1 || ! grep -q "^ESTIMATOR_RESULT sweep=$sweeps " run.log; then
        echo "Solver failed or stopped early: $PWD/run.log" >&2; exit 1
      fi
    )
  done
done
