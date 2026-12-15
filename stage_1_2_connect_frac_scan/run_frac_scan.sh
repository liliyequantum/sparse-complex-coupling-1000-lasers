#!/bin/bash#!/bin/bash
# Base parameters (constant across all sweeps)
M=200
rngw=303
# Array contains negative and positive values
CHI_SHIFT_IDX_VALUES=($(seq -6 2 -2)) 
FRAC_VALUES=($(seq 0 0.05 1))
ALL_CPU_MASKS=($(seq 66 1 128))
# Make directories for logs and errors
mkdir -p log error

# Unset DISPLAY once, as it's not needed for -nojvm -nosplash
unset DISPLAY 

MASK_INDEX=0
PIDS=()
for chi_shift_idx in "${CHI_SHIFT_IDX_VALUES[@]}"; do
    echo "--- Preparing jobs for chi_shift_idx = $chi_shift_idx ---"
    for frac in "${FRAC_VALUES[@]}"; do
     
        mask=${ALL_CPU_MASKS[$MASK_INDEX]}
        formatted_frac=$(printf "%.2f" "$frac" | tr -d '.') 

        # --- CORRECTED PART 1: SAFE TAGGING FOR FILENAMES ---
        safe_chi_shift_idx_tag=${chi_shift_idx} 
        if (( chi_shift_idx < 0 )); then
            # Replace the leading '-' with 'n' for safe file names (e.g., -8 becomes n8)
            safe_chi_shift_idx_tag="n${chi_shift_idx/-}"
        fi

        # Use the safe tag for log/error file names
        tag="M_${M}_rngw_${rngw}_chi_shift_idx_${safe_chi_shift_idx_tag}_frac_${formatted_frac}"
        # --- END CORRECTED PART ---

        # MATLAB command still uses the actual numerical value for the simulation
        MATLAB_CMD="frac_scan(${M}, ${rngw}, ${chi_shift_idx}, ${frac})"
        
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
    done # End of inner frac loop
    
done # End of outer chi_shift_idx loop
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