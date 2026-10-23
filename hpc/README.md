# High-Performance Computing (HPC) Reproduction Suite

This directory contains the original Slurm batch scripts used to run large-scale Monte Carlo parameter recovery simulations and cluster bootstrap standard error estimation on the University of Connecticut (UConn) HPC cluster.

## Slurm Job Scripts

1. **`submit_region1_application.sh`**:
   - Submits the full OPTN Region 1 New England Kidney Transplant Registry analysis ($K = 16$ centers, $N = 8{,}730$ recipients, $p = 2$ endpoints, $r = 24$ covariates).
   - Utilizes $Q = 9$ (81 nodes per cluster) 2D Gauss-Hermite quadrature.
   - Allocates 16 CPU cores via PSOCK dynamic load balancing (`parLapplyLB`).

2. **`submit_bootstrap_array.sh`**:
   - Executes $B = 100$ independent cluster bootstrap resamples as a Slurm array job (`--array=1-100`).
   - Resamples whole transplant centers with replacement ($K = 16$).
   - Calculates empirical $95\%$ percentile confidence intervals and bootstrap standard errors.

## Memory Architecture: HPC Clusters vs. Local Workstations

- **HPC Environment (`--mem=64G` to `120G`)**:
  - The large memory ceilings in the Slurm batch scripts account for high-concurrency parallel environments where 16 independent worker processes (`PSOCK`) are spawned simultaneously, each duplicating package namespaces (`Matrix`, `MomTrunc`, `fastGHQuad`, `mvtnorm`) and full cluster response vectors, alongside memory headroom for Slurm array scheduler stability.
- **Local Personal Workstations (`< 500 MB`)**:
  - For single model fits or sequential testing via `demo.R` or `fit_mvlnc(..., n_cores = 1)`, total memory consumption is under $400$ MB and runtime is typically under 60 seconds.
