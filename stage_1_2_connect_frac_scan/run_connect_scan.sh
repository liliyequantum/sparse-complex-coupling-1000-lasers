#!/bin/bash
# Make directories for logs and errors
mkdir -p log error

M=200
rngw_values=($(seq 301 720))
chi_start=0
chi_step=0.001
chi_end=0.1

# Array to store PIDs for later reference if needed
declare -A task_pids

for rngw in "${rngw_values[@]}"; do   
    log_file="./log/connect_M_${M}_rngw_${rngw}.log"
    err_file="./error/connect_M_${M}_rngw_${rngw}.err"
    
    # Tag for identifying this specific task
    task_tag="M${M}_rngw${rngw}"
    
    unset DISPLAY
    
    # Launch task in background
    nohup matlab -batch "connect_scan($M,$rngw,$chi_start,$chi_step,$chi_end)" > "$log_file" 2> "$err_file" & 
    
    # Capture the PID of the task just started
    pid=$!
    task_pids[$task_tag]=$pid
    
    # Print the PID and Tag immediately
    echo "[STARTED] PID: $pid | Tag: $task_tag"
done

wait
echo "All MATLAB tasks completed."