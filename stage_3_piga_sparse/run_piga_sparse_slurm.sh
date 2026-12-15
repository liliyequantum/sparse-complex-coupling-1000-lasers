#!/bin/bash
#SBATCH -p public                 # Adjust partition name as needed
#SBATCH -n 1                      # 1 task (the MATLAB process)
#SBATCH -c 36                     # Request 32 CPU cores per task
#SBATCH -t 7-00:00:00             # 7-day time limit
#SBATCH --mem=50G                # 100GB RAM
#SBATCH -o log/piga_%j.out        # Slurm standard output log (%j is JobID)

# 1. Environment Setup
mkdir -p log error
module purge
module load matlab/2025b          # Using the version from your scan script
unset DISPLAY 

# Keep native libs single-threaded to allow GA to manage cores
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# 2. Parameters
M=500
rng=503
rng_w=503
n_cores=36
case_type="large_lasers"

# 3. Filename Tagging
tag="piga_M_${M}_rngw_${rng_w}_rng_${rng}_ncores_${n_cores}"

# 4. Execution and Logging
LOG_FILE="log/${tag}.log"
ERR_FILE="error/${tag}.err"

{
    echo "-------------------------------------------------------"
    echo "Task Started: $(date)"
    echo "Slurm Job ID: $SLURM_JOB_ID"
    echo "System PID: $$"
    echo "Tag: $tag"
    echo "Resources: 36 Cores"
    echo "-------------------------------------------------------"
} > "$LOG_FILE"

# 5. Launch MATLAB
MATLAB_CMD="piga_sparse(${M}, ${rng_w}, ${rng}, ${n_cores}, '${case_type}')"

matlab -singleCompThread -nojvm -nosplash -batch "$MATLAB_CMD" >> "$LOG_FILE" 2> "$ERR_FILE"

echo "MATLAB task completed at: $(date)" >> "$LOG_FILE"