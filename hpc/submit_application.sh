#!/bin/bash
#SBATCH --job-name=mvlnc_reg1
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/out_reg1_%j.out

# Cluster estimation for OPTN Region 1 cohort (K = 16, N = 8,730, Q = 9)
mkdir -p logs
module load r/4.6.1

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

Rscript --vanilla run_application.R
