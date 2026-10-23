#!/bin/bash
#SBATCH --job-name=sfe_m1_reg1
#SBATCH --partition=general
#SBATCH --exclude=cn[473-479]          # Avoid preemptible/problematic nodes
#SBATCH --nodes=1                      # Single physical machine
#SBATCH --ntasks=1                     # One master R process
#SBATCH --constraint="epyc128&cpuonly" # Target AMD Epyc high-throughput node
#SBATCH --cpus-per-task=16             # 16 CPU cores (1 worker per center for K = 16 centers)
#SBATCH --mem=64G                      # 64 GB RAM (4GB per worker core)
#SBATCH --time=12:00:00                # Safe wall time (Expected runtime ~2 to 10 minutes)
#SBATCH --output=out_sfe_m1_reg1_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=aditya.vikram.sett@uconn.edu

# Load R module on UConn HPC
module load r/4.5.2

# PREVENT THREAD CONTENTION & DEADLOCKS: Single-thread lower BLAS/LAPACK
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# Set R user library path
export R_LIBS_USER=~/rlibs

echo "===================================================================="
echo "Starting SFE Method 1 (Prior-Reweighted Grid) Fitting for Region 1"
echo "Host:        $(hostname)"
echo "Start Time:  $(date)"
echo "Cores:       $SLURM_CPUS_PER_TASK"
echo "Working Dir: $(pwd)"
echo "===================================================================="

# Execute the production SFE Method 1 script
Rscript --vanilla run_sfe_method1_reg1.R

echo "===================================================================="
echo "Job Completed at: $(date)"
echo "===================================================================="
