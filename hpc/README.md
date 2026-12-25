# High-Performance Computing (HPC) Reproduction Suite

This directory provides Slurm batch scripts and standalone R entry points for running the full kidney transplant application, cluster bootstrap standard errors, parameter recovery simulations, and misspecification experiments.

## Scripts

- **`submit_application.sh` / `run_application.R`**:
  Fits the OPTN Region 1 cohort ($`K = 16`$, $`N = 8{,}730`$, $`p = 2`$, $`r = 24`$) using 2D Gauss-Hermite quadrature ($`Q = 9`$, 81 nodes), `max_iter = 200`, and `tol = 1e-4`.
- **`submit_bootstrap_array.sh` / `run_bootstrap.R`**:
  Executes $`B = 100`$ nonparametric cluster bootstrap resamples as a Slurm array (`--array=1-100`), warm-started from the converged full-sample MLE.
- **`submit_simulation_array.sh` / `run_simulation.R`**:
  Runs the 12-scenario parameter recovery design ($`K \in \{15, 30, 60\}`$, $`p_c \in \{0\%, 15\%, 35\%, 60\%\}`$, $`R = 100`$ replications per scenario).
- **`submit_misspecification.sh` / `run_misspecification.R`**:
  Runs the non-separable covariance misspecification study ($`\delta \in \{0.0, 0.5, 1.0\}`$, $`K = 30`$, $`p_c = 35\%`$, $`R = 100`$ replications).

## Core Allocation and Memory Notes

- By default, all R drivers detect `SLURM_CPUS_PER_TASK` on cluster nodes or fall back to `max(1, detectCores(logical = FALSE) - 1)` locally; adjust core counts as needed for your hardware.
- Multi-core PSOCK workers duplicate loaded package namespaces (`Matrix`, `fastGHQuad`, `MomTrunc`, `mvtnorm`), which is reflected in the Slurm `--mem` reservations.
- Single-core sequential runs (`demo.R`) use under 200 MB of RAM on a personal workstation.
