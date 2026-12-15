#!/bin/bash
# Stage 2: random rewiring of the hub structure, M = 100, rngw = 201.
# One job per (kappa, chi_idx); each job scans frac = 0:0.05:1 with
# num_repeat = 200 random samples per fraction (see frac_scan.m; the
# samples double as the GA init population of ga2/piga_rand.m).
M=100
rngw=201

# kappa values and the corresponding 1-based chi* index of the hub scan
# (argmax of S_array in connect_scan_M_100_rngw_201_kappa_*.mat):
#   kappa = 0.5 -> chi* idx 25 (chi = 0.24)
#   kappa = 1   -> chi* idx 14 (chi = 0.13)
#   kappa = 1.5 -> chi* idx 10 (chi = 0.09)
KAPPA_VALUES=("0.5" "1" "1.5")
CHI_STAR_IDX_VALUES=(25 14 10)
CHI_IDX_MIN=2              # chi_idx 1 is chi = 0 (no links) -> skipped

ALL_CPU_MASKS=($(seq 66 1 128))
# Make directories for logs and errors
mkdir -p log error

# Unset DISPLAY once, as it's not needed for -nojvm -nosplash
unset DISPLAY

MASK_INDEX=0
PIDS=()
for k in "${!KAPPA_VALUES[@]}"; do
    kappa=${KAPPA_VALUES[$k]}
    chi_star_idx=${CHI_STAR_IDX_VALUES[$k]}
    echo "--- Preparing jobs for kappa = $kappa (chi_idx = $CHI_IDX_MIN .. $chi_star_idx) ---"
    for chi_idx in $(seq "$CHI_IDX_MIN" "$chi_star_idx"); do

        mask=${ALL_CPU_MASKS[$MASK_INDEX]}
        kappa_tag=${kappa/./p}   # 0.5 -> 0p5 for safe file names
        tag="M_${M}_rngw_${rngw}_kappa_${kappa_tag}_chi_idx_${chi_idx}"

        MATLAB_CMD="frac_scan(${M}, ${rngw}, ${kappa}, ${chi_idx}, 1000)"

        # Execute the job in the background with taskset for core affinity
        nohup taskset -c "$mask" matlab -singleCompThread -nojvm -nosplash \
        -batch "$MATLAB_CMD" \
        > "log/${tag}.log" 2> "error/${tag}.err" &

        # Capture the PID, store it, and log the start
        pid=$!
        PIDS+=($pid)

        echo "[STARTED] PID: $pid | Core Mask: $mask | Tag: $tag"

        # Increment mask counter and add a small delay
        ((MASK_INDEX++))
        sleep 0.05
    done # End of inner chi_idx loop

done # End of outer kappa loop
echo "-------------------------------------------------------"
echo "Total $MASK_INDEX tasks dispatched. Waiting for completion..."
# Wait for ALL jobs to finish
if [ ${#PIDS[@]} -gt 0 ]; then
    wait "${PIDS[@]}"
    echo "All parallel tasks finished successfully."
else
    echo "No tasks were dispatched."
fi
echo "======================================================="
