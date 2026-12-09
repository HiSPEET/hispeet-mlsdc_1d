#!/usr/bin/env bash
set -euo pipefail

# Run ./run_study.sh. Edit repetitions below to change the five-run average.
# All refinement sweeps use coarsen = refine / 100.
# Fixed paths under results/ are overwritten when rerunning the study.
# PRMs disable solution/error-field output. Logs retain the solver diagnostics.
# The CSV error is the final composite L2 error over the entire active mesh.
repetitions=5
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
root=$PWD
executable=$root/../../conservation_law_ml
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export LD_LIBRARY_PATH="/home/software/vtk/root/usr/lib64:/home/software/fftw/root/usr/lib64:/usr/lib64/openmpi/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
export LC_ALL=C
mkdir -p results
printf 'dt,criterion,refine,coarsen,mean_cpu_seconds,composite_l2_error\n' > results/results.csv

for prm in prm/*/*.prm; do
  name=$(basename "$prm" .prm)
  dt_dir=$(basename "$(dirname "$prm")")
  criterion=${name%_[0-9]e-*}
  read -r dt refine coarsen < <(awk '
    $1=="dt_slab" {dt=$3} $1=="refine" {r=$3} $1=="coarsen" {c=$3}
    END {print dt,r,c}' "$prm")
  output=$root/results/$dt_dir/$name
  mkdir -p "$output"
  cp "$prm" "$output/case.prm"
  logs=()
  for ((run=1; run<=repetitions; ++run)); do
    echo "$dt_dir $name: $run/$repetitions"
    log=$output/run_$run.log
    (cd "$output" && "$executable" case) > "$log" 2>&1
    logs+=("$log")
  done
  awk -v dt="$dt" -v criterion="$criterion" -v r="$refine" -v c="$coarsen" -v repeats="$repetitions" '
    /t_run  =/ {sum+=$NF; n++}
    /Composite (component 1|density) L2 error =/ {err=$NF; errors++}
    END {
      if (n!=repeats || errors!=repeats || err !~ /^[0-9.]+[Ee][+-]?[0-9]+$/) exit 1
      printf "%s,%s,%s,%s,%.9g,%s\n",dt,criterion,r,c,sum/n,err
    }' "${logs[@]}" >> results/results.csv
done

# Section 5.2: fastest case per criterion with error <= 1.1 * global error.
awk -F, '
  NR==FNR {
    if ($2=="global_refinement") {time[$1]=$5; error[$1]=$6}
    next
  }
  FNR==1 {print $0 ",runtime_relative,error_relative"; next}
  $2!="global_refinement" && error[$1]>0 && $6<=1.1*error[$1] {
    key=$1 SUBSEP $2
    if (!(key in best) || $5<best[key]) {
      best[key]=$5; row[key]=$0 "," $5/time[$1] "," $6/error[$1]
    }
  }
  END {for (key in row) print row[key]}
  ' results/results.csv results/results.csv > results/best.csv
echo 'Done: results/results.csv and results/best.csv'
