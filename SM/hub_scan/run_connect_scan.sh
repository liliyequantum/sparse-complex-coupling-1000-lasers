#!/bin/bash
# Make directories for logs and errors
mkdir -p log error

M=50
rngw_values=($(seq 101 101))
chi_start=0
chi_step=0.03
chi_end=2.3
kappa_values=($(seq 0.5 0.1 1.5))

for kappa in "${kappa_values[@]}"; do
    for rngw in "${rngw_values[@]}"; do
        log_file="./log/connect_M_${M}_rngw_${rngw}_kappa_${kappa}.log"
        err_file="./error/connect_M_${M}_rngw_${rngw}_kappa_${kappa}.err"

        # Tag for identifying this specific task
        task_tag="M${M}_rngw${rngw}_kappa${kappa}"

        unset DISPLAY

        # Launch task in background
        nohup matlab -batch "connect_scan($M,$rngw,$chi_start,$chi_step,$chi_end,$kappa)" > "$log_file" 2> "$err_file" &

        # Print the PID and Tag immediately
        echo "[STARTED] PID: $! | Tag: $task_tag"
    done
done

wait

echo "All MATLAB tasks completed."
