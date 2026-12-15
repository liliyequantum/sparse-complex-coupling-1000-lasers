#!/bin/bash
# Stage 4: weighted GA (piga_sparse_weighted.m) BUDGET SCAN. The whole
# initial population lives on the support of the single BEST binary
# coupling matrix (final_pop{1} of the best piga_sparse_binary run per
# kappa): individual 1 exactly uniform on it, the rest weight-jittered
# around it. M = 100, rngw = 201.
#
# Scan grid: budget = f * (kappa * L_best) for
#     f = 1.0, 0.9, 0.8, 0.7, 0.6, 0.5
# x 3 GA seeds (rng_ga = 1, 2, 3) x 3 kappa = 54 runs.
# EVERY (kappa, budget, seed) combination is dispatched as its OWN MATLAB
# job with a dedicated 2-core taskset mask, so all 54 runs execute in
# parallel: 54 x 2 = 108 of the 128 cores. Wall time ~ one run (~2 days).
#
# Weights evolve on the fixed supports (no new links); sum_upper(w) is
# held at the budget exactly. Outputs: ..._rng_<r>_bfrac_<f>.mat.
# Requires the piga_sparse_binary outputs in ./data_piga_gen_500.
M=100
rngw=201
n_cores=2                # parpool workers per job
case_type="balanced"
CORES_PER_TASK=2         # width of each taskset mask (= n_cores)
CORE_START=0             # first core to use; masks are assigned upwards

KAPPA_VALUES=("0.5" "1" "1.5")
CHI_IDX_VALUES=(23 11 8)
RNG_BINARY_VALUES=(1 3 3)        # BEST binary run per kappa (rng 1 / 3 / 3)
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
    rng_binary=${RNG_BINARY_VALUES[$k]}
    kappa_tag=${kappa/./p}   # 0.5 -> 0p5 for safe file names

    for f in "${BUDGET_FRACS[@]}"; do
        f_tag=${f/./p}
        for r in "${RNG_GA_VALUES[@]}"; do
            c0=$((CORE_START + task*CORES_PER_TASK))
            c1=$((c0 + CORES_PER_TASK - 1))
            mask="${c0}-${c1}"
            tag="piga_weighted_M_${M}_rngw_${rngw}_kappa_${kappa_tag}_chi_idx_${chi_idx}_rng_${r}_bfrac_${f_tag}"

            MATLAB_CMD="piga_sparse_weighted(${M}, ${rngw}, ${kappa}, ${chi_idx}, ${r}, ${n_cores}, '${case_type}', ${f}, ${rng_binary})"

            # NOTE: no -nojvm -- piga_sparse_weighted starts a parpool (needs the JVM)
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
