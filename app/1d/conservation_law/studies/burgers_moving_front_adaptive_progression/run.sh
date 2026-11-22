#!/usr/bin/env bash
set -euo pipefail

dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
solver=${SOLVER_EXECUTABLE:-${dir}/../../../../../build/app/1d/conservation_law/conservation_law_ml}
[[ -x "$solver" ]] || { echo "Set SOLVER_EXECUTABLE to conservation_law_ml" >&2; exit 1; }
solver=$(cd -- "$(dirname -- "$solver")" && pwd)/$(basename -- "$solver")
export OMP_NUM_THREADS=1

(( $# == 0 )) || { echo "Usage: ./run.sh" >&2; exit 1; }
echo "Running adaptive_mlsdc"
mkdir -p "$dir/results/adaptive_mlsdc"
cp "$dir/adaptive_mlsdc.prm" "$dir/results/adaptive_mlsdc/case.prm"
cd -- "$dir/results/adaptive_mlsdc"
"$solver" case 2>&1 | tee run.log
# The solver can STOP with status zero before completing time integration.
grep -q '^[[:space:]]*t_run[[:space:]]*=' run.log
