#!/bin/bash

mkdir -p log error

M_values=(1000)
base_rngw_values=(701 702 703)
chi_start=0.01
chi_step=0.001
chi_end=0.02

len=${#M_values[@]}

for (( i=0; i<$len; i++ )); do
    M=${M_values[$i]}
    
    offset=$(( i * 100 ))

    for base_rngw in "${base_rngw_values[@]}"; do
        rngw=$(( base_rngw + offset ))
        
        task_tag="random_coupling_M_${M}_rngw_${rngw}"
        log_file="./log/${task_tag}.log"
        err_file="./error/${task_tag}.err"
        
        unset DISPLAY      
        nohup matlab -batch "random_coupling_scan($M,$rngw,$chi_start,$chi_step,$chi_end)" > "$log_file" 2> "$err_file" & 
        
        pid=$!
        echo "[STARTED] PID: $pid | Tag: $task_tag | M: $M | Cores: $cores | rngw: $rngw"
    done
done

wait
echo "All MATLAB tasks completed."