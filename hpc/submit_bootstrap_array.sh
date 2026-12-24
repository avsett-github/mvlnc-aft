#!/bin/bash
#SBATCH --job-name=mvlnc_boot
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=1-100%25
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/out_boot_%a.out

# Nonparametric cluster bootstrap array (B = 100 resamples, Q = 9)
mkdir -p logs boot_results
module load r/4.6.1

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

Rscript --vanilla run_bootstrap.R
