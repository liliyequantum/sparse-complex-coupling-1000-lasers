#!/bin/bash
#SBATCH -p public                 # Remapped from 'general' to 'public'
#SBATCH -n 1                      # 1 task per array element
#SBATCH -c 1                      # 1 CPU core per task (replaces taskset)
#SBATCH -t 5-00:00:00             # 8-hour time limit
#SBATCH --mem=20G                  # 4GB RAM per task
#SBATCH --array=0-188             # 189 total tasks (9 chi * 21 frac)
#SBATCH -o log/slurm_%A_%a.out    # Slurm standard output log

# 1. Environment Setup
mkdir -p log error
module purge
module load matlab/2025b          # Use confirmed loaded version
unset DISPLAY 

# 2. Parameters
M=800
rngw=603
chi_shift_idx_values=(-5 -4 -3 -2 -1 0 2 4 6)

# 3. Task Mapping Logic
# Determine which Chi and Frac to use based on the Array ID
CHI_PTR=$(( SLURM_ARRAY_TASK_ID / 21 ))    # Index for chi_shift_idx_values (0-6)
FRAC_PTR=$(( SLURM_ARRAY_TASK_ID % 21 ))   # Index for FRAC calculation (0-20)

chi_shift_idx=${chi_shift_idx_values[$CHI_PTR]}
frac=$(echo "$FRAC_PTR * 0.05" | bc -l)

# 4. Filename Tagging (Same as your original logic)
formatted_frac=$(printf "%.2f" "$frac" | tr -d '.')
safe_chi_shift_idx_tag=${chi_shift_idx} 
if (( chi_shift_idx < 0 )); then
    safe_chi_shift_idx_tag="n${chi_shift_idx/-}"
fi

tag="M_${M}_rngw_${rngw}_chi_shift_idx_${safe_chi_shift_idx_tag}_frac_${formatted_frac}"

# 5. Execution and Logging
# We print the PID of the shell ($$) and the task details to your specific log
LOG_FILE="log/${tag}.log"
ERR_FILE="error/${tag}.err"

{
    echo "-------------------------------------------------------"
    echo "Task Started: $(date)"
    echo "Slurm Array ID: $SLURM_ARRAY_TASK_ID"
    echo "System PID: $$"
    echo "Tag: $tag"
    echo "-------------------------------------------------------"
} > "$LOG_FILE"

# Execute MATLAB without manual taskset (Slurm manages the core)
MATLAB_CMD="frac_scan(${M}, ${rngw}, ${chi_shift_idx}, ${frac})"
matlab -singleCompThread -nojvm -nosplash -batch "$MATLAB_CMD" >> "$LOG_FILE" 2> "$ERR_FILE"