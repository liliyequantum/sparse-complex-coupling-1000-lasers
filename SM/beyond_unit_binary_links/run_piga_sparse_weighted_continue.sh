#!/bin/bash
# Stage 4 CONTINUATION: extend every finished piga_sparse_weighted run
# from generation 500 to 1000 (piga_sparse_weighted_continue.m). Each run
# restarts from its saved final population (final_pop/final_fitness in
# ./data_piga_gen_500) with identical GA settings and writes the full
# 1..1000 history to ./data_piga_gen_1000 under the same file name.
#
# Same scan grid and dispatch as run_piga_sparse_weighted.sh:
# 6 budget fractions x 3 GA seeds x 3 kappa = 54 jobs, each on its own
# 2-core taskset mask (54 x 2 = 108 of the 128 cores).
M=100
rngw=201
n_cores=2                # parpool workers per job
case_type="balanced"     # MUST match the original runs
gen_target=1000
CORES_PER_TASK=2         # width of each taskset mask (= n_cores)
CORE_START=0             # first core to use; masks are assigned upwards

KAPPA_VALUES=("0.5" "1" "1.5")
CHI_IDX_VALUES=(23 11 8)
BUDGET_FRACS=("1.0" "0.9" "0.8" "0.7" "0.6" "0.5")
RNG_GA_VALUES=(1 2 3)            # GA seeds per budget (seed robustness)

# Keep native libs single-threaded inside each worker
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

mkdir -p log error
unset DISPLAY

PIDS=()
task=0
for k in "${!KAPPA_VALUES[@]}"; do
    kappa=${KAPPA_VALUES[$k]}
    chi_idx=${CHI_IDX_VALUES[$k]}
    kappa_tag=${kappa/./p}   # 0.5 -> 0p5 for safe file names

    for f in "${BUDGET_FRACS[@]}"; do
        f_tag=${f/./p}
        for r in "${RNG_GA_VALUES[@]}"; do
            c0=$((CORE_START + task*CORES_PER_TASK))
            c1=$((c0 + CORES_PER_TASK - 1))
            mask="${c0}-${c1}"
            tag="piga_weighted_continue_M_${M}_rngw_${rngw}_kappa_${kappa_tag}_chi_idx_${chi_idx}_rng_${r}_bfrac_${f_tag}"

            MATLAB_CMD="piga_sparse_weighted_continue(${M}, ${rngw}, ${kappa}, ${chi_idx}, ${r}, ${n_cores}, '${case_type}', ${f}, ${gen_target})"

            # NOTE: no -nojvm -- the continuation starts a parpool (needs the JVM)
            nohup taskset -c "$mask" matlab -nodisplay -nosplash \
            -batch "$MATLAB_CMD" \
            > "log/${tag}.log" 2> "error/${tag}.err" &

            pid=$!
            PIDS+=($pid)
            echo "[STARTED] PID: $pid | Cores: $mask | Tag: $tag"
            task=$((task + 1))
            sleep 2   # stagger MATLAB/parpool startups
        done
    done
done

echo "-------------------------------------------------------"
echo "Total ${#PIDS[@]} tasks dispatched on cores ${CORE_START}-$((CORE_START + task*CORES_PER_TASK - 1)). Waiting for completion..."
if [ ${#PIDS[@]} -gt 0 ]; then
    wait "${PIDS[@]}"
    echo "All parallel tasks finished."
else
    echo "No tasks were dispatched."
fi
echo "======================================================="
