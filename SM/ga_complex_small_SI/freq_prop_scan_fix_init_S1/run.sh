#!/bin/bash
# run.sh
#
# Launches the four freq_prop (forward-only, |Delta_p - Delta_q| ansatz)
# scans behind Fig. S1(a-d): diode (alpha=5, tau=3), VCSEL alpha=2/tau=1
# (b), VCSEL alpha=0/tau=0.1 (c), Kuramoto (d), on the M=20 disorder
# realization num_rng_w=1234, std_w=14 (../freq_disorders/M_20/), with
# max_K_budget=40. exp_sync.m integrates every K from the SAME fixed
# initial state (free-running lasers with equal phases; no
# continuation/warm-start across K), so only the forward sweep
# (0:dk:max_k) is run. Plot with plot_S1.m.

mkdir -p log error

if command -v matlab >/dev/null 2>&1; then
    MATLAB_BIN=matlab
else
    MATLAB_BIN="/Applications/MATLAB_R2026a.app/bin/matlab"
fi

M=20
num_rng_w=1234
std_w=14
max_K_budget=40
freq_fit_logic=1
coupling_type="freq_prop"

# panel : laser_type : alpha : tau
panels=(
  "a:diode:5:3"
  "b:vcsel:2:1"
  "c:vcsel:0:0.1"
  "d:kuramoto:0:0"
)

pids=()
tags=()

for spec in "${panels[@]}"; do
    IFS=':' read -r panel laser alpha tau <<< "$spec"

    tag="${coupling_type}_scan_M_${M}_alpha_${alpha}_tau_${tau}_freq_${freq_fit_logic}_${laser}_rngw_${num_rng_w}_stdw_${std_w}_maxKbudget_${max_K_budget}"
    log_file="./log/${tag}.log"
    err_file="./error/${tag}.err"

    unset DISPLAY

    nohup "$MATLAB_BIN" -batch "coupling_topology('${coupling_type}', ${M}, ${alpha}, ${tau}, ${max_K_budget}, ${freq_fit_logic}, '${laser}', ${num_rng_w}, ${std_w})" \
        > "$log_file" 2> "$err_file" &

    pid=$!
    pids+=($pid)
    tags+=("panel(${panel}) ${tag}")

    echo "[STARTED] PID: $pid | $panel | Tag: $tag"
done

echo "---------------------------------------------------"
echo "All 4 panel jobs launched. Waiting for them to finish..."
echo "---------------------------------------------------"

for i in "${!pids[@]}"; do
    current_pid="${pids[$i]}"
    current_tag="${tags[$i]}"

    wait "$current_pid"
    exit_code=$?

    if [ $exit_code -eq 0 ]; then
        echo "[SUCCESS] Finished: $current_tag"
    else
        echo "[FAILED]  Crashed (Code $exit_code): $current_tag"
        echo "             Check error log for this tag under ./error/"
    fi
done

echo "---------------------------------------------------"
echo "All MATLAB task tracking completed."
