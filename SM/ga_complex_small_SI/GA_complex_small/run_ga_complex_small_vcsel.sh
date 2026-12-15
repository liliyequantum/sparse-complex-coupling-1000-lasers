#!/bin/bash
# Make directories for logs and errors

# ── Fixed parameters ──────────────────────────────────────────────
alpha=2
tau=1
M=20
laser_type="vcsel"
case_type="balanced"
detuning_mode="file"
detuning_input=1234
init_mode="warm"
n_warm="[]"
# Phase symmetry of the coupling matrix (complex coupling only):
#   "symmetric"     K_ji = K_ij        (complex-symmetric, phase_ji = +phase_ij)
#   "antisymmetric" K_ji = conj(K_ij)  (Hermitian,         phase_ji = -phase_ij)
phase_symmetry="antisymmetric"

# ── Sweep axes ────────────────────────────────────────────────────
K_budget_values=(10)

num_rng_ga_values=(1 2 3 4 5)
coupling_type_values=("real" "complex")   # "real": Fig. S1(e-h) and Figs. S2-S3; "complex": complex (Hermitian) coupling GA

pids=()
tags=()
errs=()

for num_rng_ga in "${num_rng_ga_values[@]}"; do
    for coupling_type in "${coupling_type_values[@]}"; do
        for K_budget in "${K_budget_values[@]}"; do
            mkdir -p "log_${laser_type}_${coupling_type}" "error_${laser_type}_${coupling_type}"

            tag="ga_M_${M}_${case_type}_${init_mode}_K_${K_budget}_rng_${num_rng_ga}_${coupling_type}_${phase_symmetry}_alpha_${alpha}_tau_${tau}"
            log_file="./log_${laser_type}_${coupling_type}/${tag}.log"
            err_file="./error_${laser_type}_${coupling_type}/${tag}.err"

            unset DISPLAY
            nohup matlab -batch "ga_complex_small(${alpha}, ${tau}, ${M}, ${K_budget}, ${num_rng_ga}, '${case_type}', '${detuning_mode}', ${detuning_input}, '${init_mode}', ${n_warm}, '${coupling_type}', '${laser_type}', '${phase_symmetry}')" \
                > "$log_file" 2> "$err_file" &

            pid=$!
            pids+=($pid)
            tags+=("$tag")
            errs+=("$err_file")
            echo "[STARTED] PID: $pid | $laser_type laser | Tag: $tag"

        done
    done
done

echo "---------------------------------------------------"
echo "All tasks launched ($(( ${#pids[@]} )) jobs). Waiting for them to finish..."
echo "---------------------------------------------------"

for i in "${!pids[@]}"; do
    current_pid="${pids[$i]}"
    current_tag="${tags[$i]}"
    wait $current_pid
    exit_code=$?
    if [ $exit_code -eq 0 ]; then
        echo "[SUCCESS] Finished: $current_tag"
    else
        echo "[FAILED]  Crashed (Code $exit_code): $current_tag"
        echo "          Check error log: ${errs[$i]}"
    fi
done

echo "---------------------------------------------------"
echo "All MATLAB task tracking completed."