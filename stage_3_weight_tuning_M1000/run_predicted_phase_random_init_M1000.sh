#!/bin/bash
# Random-initial-phase test of the weight-tuned M = 1000 optima
# (predicted_phase_random_init_M1000.m): for every coupling budget
# rho = 0.7 ... 1 (0.5 and 0.6 are excluded: their best <S> is too low for
# reliable frequency locking), twenty 400-ns LK runs from random initial phases
# (rng(1000+seed), the same seeds as the M = 100 test of Fig. S15,
# supp_initial_phase), plus one equal-phase run per budget. Data for the
# Fig. S16, supp_initial_phase_M1000 (plot: supp_initial_phase_M1000_plot.m).
#
# Run from this folder on the server (same folder as the
# weight GA; needs ../lk_dde23_sparse_phase_opt.m, ../freq_disorders/,
# ./data_piga_weighted_M1000/ with the *_final.mat or *_ckpt.mat of every
# budget -- the .m prefers _final).
#
# FOUR MATLAB JOBS, ONE PER BUDGET (RHO_ONLY), unpinned but each capped
# at NTHREADS computational threads; each job writes its own checkpoint
#   ./phase_transfer_weighted_results/predicted_phase_random_init_M1000_bfrac_<rho>.mat
# after EVERY seed, so a killed job resumes where it stopped (finished
# (budget, seed) pairs are skipped on restart). Runtime: ~45-60 s per
# 400-ns run -> ~20 min per job, all four in parallel.
# RAM: dde23 stores the full 400-ns solution, ~2 GB per run; MATLAB keeps
# freed memory pooled, so one 20-seed job can grow to ~10-20 GB RSS --
# fine on the server, do NOT run all four on a 16 GB laptop.
#
# USAGE
#   bash run_predicted_phase_random_init_M1000.sh              all four budgets
#   SMOKE=1 bash run_predicted_phase_random_init_M1000.sh      1 seed per budget (MAX_SEEDS=1)
#   BUDGETS="0.7 1" bash run_predicted_phase_random_init_M1000.sh   subset of budgets
#   NTHREADS=12 bash run_predicted_phase_random_init_M1000.sh  more threads per job
#   (RESUME needs no flag: relaunching skips everything already in the checkpoints)
#
# Progress:  tail -f log/predinit_M1000_bfrac_*.log
# Collect:   copy ./phase_transfer_weighted_results/predicted_phase_random_init_M1000_bfrac_*.mat
#            back into ./phase_transfer_weighted_results/ on the Mac;
#            supp_initial_phase_M1000_plot.m merges them with any combined-file data.
M=1000
BUDGET_FRACS=(${BUDGETS:-"0.7" "1" "0.9" "0.8"})   # no 0.5/0.6: <S> too low there for frequency locking
NTHREADS=${NTHREADS:-8}       # computational threads per MATLAB job -- NO core
                              # pinning: each job caps its own thread count
                              # (maxNumCompThreads) and the OS scheduler places
                              # the threads on free cores, so the jobs never
                              # collide with core-pinned jobs such as the GA.

total=$(( ${#BUDGET_FRACS[@]} * NTHREADS ))
if [ "$total" -gt 50 ]; then
    echo "ERROR: ${#BUDGET_FRACS[@]} jobs x ${NTHREADS} threads = ${total} > 50-core allowance." >&2
    echo "       Lower NTHREADS or BUDGETS (e.g. NTHREADS=8, or BUDGETS=\"0.7 1 0.9\")." >&2
    exit 1
fi
export OMP_NUM_THREADS=$NTHREADS
export MKL_NUM_THREADS=$NTHREADS
export OPENBLAS_NUM_THREADS=$NTHREADS

SMOKE=${SMOKE:-0}
if [ "$SMOKE" = "1" ]; then
    export MAX_SEEDS=1
    echo "*** SMOKE TEST: 1 new seed per budget ***"
fi

mkdir -p log error phase_transfer_weighted_results
unset DISPLAY

PIDS=()
task=0
for f in "${BUDGET_FRACS[@]}"; do
    f_g=$(printf '%g' "$f")
    f_tag=${f_g/./p}
    tag="predinit_M${M}_bfrac_${f_tag}"
    [ "$SMOKE" = "1" ] && tag="${tag}_smoke"

    nohup env RHO_ONLY="$f_g" NTHREADS="$NTHREADS" matlab -nodisplay -nosplash -nojvm \
    -batch "predicted_phase_random_init_M1000" \
    > "log/${tag}.log" 2> "error/${tag}.err" &

    pid=$!
    PIDS+=($pid)
    echo "[STARTED] PID: $pid | threads: $NTHREADS | rho = $f_g | log/${tag}.log"
    task=$((task + 1))
    sleep 2
done

echo "-------------------------------------------------------"
echo "${#PIDS[@]} jobs dispatched, ${NTHREADS} threads each (unpinned, $total total)."
echo "Progress: grep -h '^ *[0-9]* |' log/predinit_M${M}_bfrac_*.log | wc -l   (out of $((20 * ${#PIDS[@]})))"
if [ ${#PIDS[@]} -gt 0 ]; then
    wait "${PIDS[@]}"
    echo "All jobs finished."
fi
echo "======================================================="
