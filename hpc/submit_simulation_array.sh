#!/bin/bash
#SBATCH --job-name=mvlnc_sim
#SBATCH --partition=lo-core
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=1-12
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/out_sim_scen_%a.out

# Monte Carlo parameter recovery array (12 scenarios x 100 reps, Q = 9)
mkdir -p logs sim_results
module load r/4.6.1

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

Rscript --vanilla run_simulation.R --scenario="$SLURM_ARRAY_TASK_ID" \
  --qpts=9 --reps=100
