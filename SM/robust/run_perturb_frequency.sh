#!/bin/bash

mkdir -p log error

M_values=(24 50 100 200 300 500 800 1000)
cores_values=(1 1 2 11 16 16 20 32)
base_rngw_values=(1 2 3)
num_sample=10

len=${#M_values[@]}

for (( i=0; i<$len; i++ )); do
    M=${M_values[$i]}
    cores=${cores_values[$i]}
    
    offset=$(( i * 100 ))

    for base_rngw in "${base_rngw_values[@]}"; do
        rngw=$(( base_rngw + offset ))
        
        task_tag="perturb_frequency_M_${M}_rngw_${rngw}_cores_${cores}"
        log_file="./log/${task_tag}.log"
        err_file="./error/${task_tag}.err"
        
        unset DISPLAY      
        nohup matlab -batch "perturb_frequency($M, $rngw, $cores, $num_sample)" > "$log_file" 2> "$err_file" & 
        
        pid=$!
        echo "[STARTED] PID: $pid | Tag: $task_tag | M: $M | Cores: $cores | rngw: $rngw"
    done
done

wait
echo "All MATLAB tasks completed."