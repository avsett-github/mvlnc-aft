#!/bin/bash
#SBATCH --job-name=boot_sfe_reg1
#SBATCH --partition=general
#SBATCH --exclude=cn[473-479]          # Avoid preemptible/problematic nodes
#SBATCH --nodes=1                      # Single physical machine per task
#SBATCH --ntasks=1                     # One master R process per replicate
#SBATCH --constraint="epyc128&cpuonly" # Target AMD Epyc high-throughput nodes
#SBATCH --array=1-100%25               # B = 100 Bootstrap Replicates (max 25 concurrent)
#SBATCH --cpus-per-task=62             # 50 CPU cores per bootstrap task
#SBATCH --mem=186G                     # 150 GB RAM per task (general partition limit 12 hrs)
#SBATCH --time=12:00:00                # General partition wall time limit
#SBATCH --output=logs/out_boot_%a.out  # Save replicate log to logs/ directory
#SBATCH --mail-type=ALL
#SBATCH --mail-user=aditya.vikram.sett@uconn.edu

# ==============================================================================
# SFE Method 1 Cluster Bootstrap Standard Error Execution on UConn HPC
# Application: UNOS Kidney Transplant Registry — OPTN Region 1 (K = 16, N = 8,730)
# Replicates: B = 100 (Warm-started from Converged Full-Sample SFE Method 1 MLE)
# Quadrature: 2D Gauss-Hermite Grid with Q = 9 (81 nodes)
# ==============================================================================

# Ensure logs and results directories exist
mkdir -p logs boot_results


module load r/4.6.1



# PREVENT THREAD CONTENTION & DEADLOCKS: Single-thread lower BLAS/LAPACK
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# Set R user library path for packages installed in ~/rlibs
export R_LIBS_USER=~/rlibs

echo "===================================================================="
echo "Starting SFE Method 1 Bootstrap Replicate Task Array on UConn HPC"
echo "Array Task ID:    $SLURM_ARRAY_TASK_ID / 100"
echo "Host Node:        $(hostname)"
echo "Start Timestamp:  $(date)"
echo "Allocated Cores:  $SLURM_CPUS_PER_TASK"
echo "Allocated Memory: $SLURM_MEM_PER_NODE MB"
echo "Partition:        general"
echo "Working Dir:      $(pwd)"
echo "===================================================================="

# Execute the single bootstrap replicate R script
Rscript --vanilla run_single_bootstrap_task.R

echo "===================================================================="
echo "Bootstrap Replicate #$SLURM_ARRAY_TASK_ID Finished at: $(date)"
echo "===================================================================="
