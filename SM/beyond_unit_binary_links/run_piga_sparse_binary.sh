#!/bin/bash
# Stage 3: island-model GA (piga_sparse_binary.m) seeded from the Stage-2 rewiring
# samples, M = 100, rngw = 201. One job per (kappa, rng_ga): 3 kappa values,
# each at its Stage-2 rewiring optimum chi_idx (argmax of S_max_array in
# data_frac_scan_pro), times 3 GA seeds = 9 tasks, 2 cores each = 18 cores.
#   kappa = 0.5 -> chi_idx 23 (chi_real = 0.1958, S = 0.9361)
#   kappa = 1   -> chi_idx 11 (chi_real = 0.0998, S = 0.8989)
#   kappa = 1.5 -> chi_idx  8 (chi_real = 0.0705, S = 0.8654)
# Fitness is evaluated on kappa*A, so the GA scores are directly comparable
# to the Stage 1/2 curves. Output: ./data_piga_gen_500/piga_sparse_binary_M_*_kappa_*.mat
M=100
rngw=201
n_cores=2               # parpool workers per job
case_type="local_minima"

KAPPA_VALUES=("0.5" "1" "1.5")
CHI_IDX_VALUES=(23 11 8)
RNG_GA_VALUES=(1 2 3)

# Each job gets a 2-core RANGE for its parpool: 66-67, 68-69, ..., 82-83
CPU_START=66

# Keep native libs single-threaded inside each worker
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

mkdir -p log error
unset DISPLAY

PIDS=()
TASK_INDEX=0
for k in "${!KAPPA_VALUES[@]}"; do
    kappa=${KAPPA_VALUES[$k]}
    chi_idx=${CHI_IDX_VALUES[$k]}
    kappa_tag=${kappa/./p}   # 0.5 -> 0p5 for safe file names

    for rng_ga in "${RNG_GA_VALUES[@]}"; do
        core_lo=$((CPU_START + TASK_INDEX*n_cores))
        core_hi=$((core_lo + n_cores - 1))
        mask="${core_lo}-${core_hi}"
        tag="piga_binary_M_${M}_rngw_${rngw}_kappa_${kappa_tag}_chi_idx_${chi_idx}_rng_${rng_ga}"

        MATLAB_CMD="piga_sparse_binary(${M}, ${rngw}, ${kappa}, ${chi_idx}, ${rng_ga}, ${n_cores}, '${case_type}')"

        # NOTE: no -nojvm here -- piga_sparse_binary starts a parpool, which needs the JVM
        nohup taskset -c "$mask" matlab -nodisplay -nosplash \
        -batch "$MATLAB_CMD" \
        > "log/${tag}.log" 2> "error/${tag}.err" &

        pid=$!
        PIDS+=($pid)
        echo "[STARTED] PID: $pid | Cores: $mask | Tag: $tag"
        ((TASK_INDEX++))
        sleep 0.5
    done
done

echo "-------------------------------------------------------"
echo "Total ${#PIDS[@]} tasks dispatched. Waiting for completion..."
if [ ${#PIDS[@]} -gt 0 ]; then
    wait "${PIDS[@]}"
    echo "All parallel tasks finished."
else
    echo "No tasks were dispatched."
fi
echo "======================================================="
