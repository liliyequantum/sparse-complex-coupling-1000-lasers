#!/usr/bin/env bash
set -euo pipefail

mkdir -p log error

# Keep native libs single-threaded
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

M_values=(800)
rng=601
rng_w=601
n_cores=36
case_type="large_lasers"   # <-- quote here is good practice

CPU_MASKS=("0-35")

pids=()
for idx in "${!M_values[@]}"; do
    M="${M_values[$idx]}"
    mask="${CPU_MASKS[$idx]}"

    tag="piga_M_${M}_rngw_${rng_w}_rng_${rng}_ncores_${n_cores}"
    echo ">>> Running $tag on CPU(s) $mask"

    taskset -c "$mask" matlab -singleCompThread -nojvm -batch \
        "piga_sparse(${M},${rng_w},${rng},${n_cores},'${case_type}');" \
        > "log/${tag}.log" 2> "error/${tag}.err" &

    pid=$!
    pids+=("$pid")
    echo "    PID $pid -> $tag"
done

for pid in "${pids[@]}"; do
    wait "$pid"
done
echo "All MATLAB tasks completed."
