#!/bin/bash
#SBATCH --job-name=mvlnc_mis
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=1-3
#SBATCH --cpus-per-task=30
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=logs/out_mis_scen_%a.out

# Covariance misspecification sensitivity array (delta in {0, 0.5, 1}, Q = 9)
mkdir -p logs misspec_results
module load r/4.6.1

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

Rscript --vanilla run_misspecification.R --scenario="$SLURM_ARRAY_TASK_ID" \
  --qpts=9 --reps=100
