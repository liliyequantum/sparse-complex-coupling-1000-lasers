#!/bin/bash
# Weight GA on the FIXED link support of the M = 1000 Stage-3 binary
# optimum (Fig. S7(d), piga_sparse_M_1000_rng_701_n_cores32.mat, rngw 701,
# kappa = 1): piga_sparse_weighted_M1000.m, BUDGET SCAN
#     rho = 0.5, 0.6, 0.7, 0.8, 0.9, 1.0   (K_tot = rho * kappa * L, L = 5823)
# Six MATLAB jobs, ONE per rho, each with its own 32-worker parpool on a
# contiguous 32-core taskset mask: 0-31, 32-63, ..., 160-191 (192 of the
# 200 cores reserved for this scan; the MATLAB client of each job lives
# inside its own mask, the remaining cores stay free for the OS).
# popSize 200 (same as the binary GA piga_sparse.m: 200 individuals,
# 4 islands x 50) = 7 parfor rounds of 32 evaluations per generation
# (6 full rounds + one of 8; ~11-15 s per M = 1000 evaluation -> ~80-105 s
# per generation, plus one extra round every 10 generations for the
# migrants -> ~24-30 h for 1000 generations). Every 50 generations ONE
# checkpoint file per rho is OVERWRITTEN (full population + rng state, so
# a killed job can be resumed bit-exactly, see RESUME below) and a small
# ..._gen_<g>_best.mat keeps that checkpoint's best weights. Outputs in
# ./data_piga_weighted_M1000/piga_weighted_M_1000_rngw_701_kappa_1_bfrac_<rho>_ckpt.mat
# (MATLAB writes rho with %g: 1.0 -> bfrac_1), ..._gen_<g>_best.mat, ..._final.mat.
#
# USAGE
#   bash run_piga_sparse_weighted_M1000.sh            production, 1000 generations
#   SMOKE=1 bash run_piga_sparse_weighted_M1000.sh    2-generation smoke test on the
#                                                     same six core masks (popSize 32,
#                                                     checkpoint every generation)
#   RESUME=1 bash run_piga_sparse_weighted_M1000.sh   restart every rho from its
#                                                     latest checkpoint (after a crash)
#   RESUME=1 NGEN=2000 bash run_piga_sparse_weighted_M1000.sh
#                                                     CONTINUE finished runs: loads the
#                                                     _ckpt.mat (generation 1000) of every
#                                                     rho and evolves it to generation 2000
#                                                     (best_fitness history is concatenated)
#   NCORES=40 bash run_piga_sparse_weighted_M1000.sh  other pool width (mask width follows)
#   POP=192 bash run_piga_sparse_weighted_M1000.sh    other population (must be a multiple
#                                                     of 8; 192 = exactly 6 rounds of 32)
#
# BEFORE THE PRODUCTION LAUNCH measure the peak RAM of one M = 1000
# evaluation: on a Mac one evaluation peaked at ~4.2 GB RSS (0.6 GB of it is
# MATLAB itself), so 192 workers may need ~0.8 TB at the same moment. Run
# SMOKE=1 and watch `top` (RSS of the MATLABWorker processes) and `free -g`.
M=1000
rngw=701
kappa=1
rng_ga=1                 # GA seed (same for every rho, as in the M = 100 scan)
n_cores=${NCORES:-32}    # parpool workers per job (passes the M >= 800 cap of 100)
case_type="balanced"     # same operators as the M = 100 runs of SI Sec. S6-B
numGenerations=${NGEN:-1000}
ckpt_interval=50
popSize=${POP:-200}      # 200 = 4 islands x 50, as in the binary GA
CORES_PER_TASK=$n_cores  # width of each taskset mask (= n_cores)
CORE_START=0             # first core to use; masks are assigned upwards

BUDGET_FRACS=("0.5" "0.6" "0.7" "0.8" "0.9" "1.0")

SMOKE=${SMOKE:-0}
RESUME=${RESUME:-0}
if [ "$SMOKE" = "1" ]; then
    case_type="test"     # 2 islands, migration every generation -> every code path
    numGenerations=2
    ckpt_interval=1
    popSize=$((n_cores - n_cores % 8))   # one parfor round per generation, multiple of 8
    echo "*** SMOKE TEST: ${numGenerations} generations, popSize ${popSize}, case_type ${case_type} ***"
fi

# Keep native libs single-threaded inside each worker
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

mkdir -p log error
unset DISPLAY

PIDS=()
task=0
for f in "${BUDGET_FRACS[@]}"; do
    f_tag=${f/./p}
    c0=$((CORE_START + task*CORES_PER_TASK))
    c1=$((c0 + CORES_PER_TASK - 1))
    mask="${c0}-${c1}"
    tag="piga_weighted_M_${M}_rngw_${rngw}_kappa_${kappa}_rng_${rng_ga}_bfrac_${f_tag}"
    [ "$SMOKE" = "1" ] && tag="${tag}_smoke"

    resume_arg=""
    if [ "$RESUME" = "1" ]; then
        # the (single, overwritten) checkpoint of this rho; MATLAB writes the
        # fraction with %g, i.e. 1.0 -> bfrac_1, 0.5 -> bfrac_0.5
        f_g=$(printf '%g' "$f")
        ck="data_piga_weighted_M1000/piga_weighted_M_${M}_rngw_${rngw}_kappa_${kappa}_bfrac_${f_g}_ckpt.mat"
        [ -f "$ck" ] || ck=""
        if [ -n "$ck" ]; then
            resume_arg=", [], '${ck}'"
            tag="${tag}_resume_to_${numGenerations}"
            echo "[RESUME] rho ${f} from ${ck} -> generation ${numGenerations}"
        else
            echo "[RESUME] rho ${f}: no checkpoint found, starting from generation 0"
        fi
    fi

    MATLAB_CMD="piga_sparse_weighted_M1000(${M}, ${rngw}, ${kappa}, ${rng_ga}, ${n_cores}, '${case_type}', ${f}, ${numGenerations}, ${ckpt_interval}, ${popSize}${resume_arg})"

    # NOTE: no -nojvm -- piga_sparse_weighted_M1000 starts a parpool (needs the JVM)
    nohup taskset -c "$mask" matlab -nodisplay -nosplash \
    -batch "$MATLAB_CMD" \
    > "log/${tag}.log" 2> "error/${tag}.err" &

    pid=$!
    PIDS+=($pid)
    echo "[STARTED] PID: $pid | Cores: $mask | Tag: $tag"
    echo "          $MATLAB_CMD"
    task=$((task + 1))
    sleep 2   # stagger MATLAB/parpool startups
done

echo "-------------------------------------------------------"
echo "Total ${#PIDS[@]} tasks dispatched on cores ${CORE_START}-$((CORE_START + task*CORES_PER_TASK - 1)). Waiting for completion..."
echo "Progress: grep -h 'Generation' log/piga_weighted_M_${M}_*.log | tail"
if [ ${#PIDS[@]} -gt 0 ]; then
    wait "${PIDS[@]}"
    echo "All parallel tasks finished."
else
    echo "No tasks were dispatched."
fi
echo "======================================================="
