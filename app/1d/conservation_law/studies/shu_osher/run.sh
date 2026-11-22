#!/usr/bin/env bash
set -euo pipefail

dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
solver=${SOLVER_EXECUTABLE:-${dir}/../../../../../build/app/1d/conservation_law/conservation_law_ml}
[[ -x "$solver" ]] || { echo "Set SOLVER_EXECUTABLE to conservation_law_ml" >&2; exit 1; }
solver=$(cd -- "$(dirname -- "$solver")" && pwd)/$(basename -- "$solver")
export OMP_NUM_THREADS=1

# With no arguments, run all five cases once. Arguments select individual cases.
if (( $# == 0 )); then
  set -- sdc_level1 sdc_level2 sdc_level3 adaptive_mlsdc reference
fi
for name in "$@"; do
  case "$name" in
    sdc_level1|sdc_level2|sdc_level3|adaptive_mlsdc|reference) ;;
    *) echo "Unknown case: $name" >&2; exit 1 ;;
  esac
done

for name in "$@"; do
  echo "Running $name"
  mkdir -p "$dir/results/$name"
  cp "$dir/$name.prm" "$dir/results/$name/case.prm"
  (
    cd -- "$dir/results/$name"
    "$solver" case 2>&1 | tee run.log
    # The solver can STOP with status zero before completing time integration.
    grep -q '^[[:space:]]*t_run[[:space:]]*=' run.log
  )
done
