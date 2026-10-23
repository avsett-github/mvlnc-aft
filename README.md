# mvlnc-aft

**Clustered Matrix-Variate Log-Normal Accelerated Failure Time (AFT) Survival Regression with Ragged Dimensions and Right Censoring**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-%3E%3D%204.0.0-blue.svg)](https://www.r-project.org/)

This repository provides the official implementation, replication routines, and standalone publication tables and figures for the manuscript:

> **"A Clustered Matrix-Variate Log-Normal Survival Model for Paired Kidney Transplant Endpoints under Ragged Institutional Dimensions"**  
> *Biometrics* (Submitted).

---

## Overview

The `mvlnc-aft` package provides tools for joint survival regression of multiple correlated failure times (e.g., allograft failure and recipient mortality) clustered within institutions (e.g., hospital transplant centers) with highly unequal patient volumes (*ragged dimensions*):

$$\mathbf{Y}_{k,s} = \mathbf{B}\mathbf{X}_{k,s} + \mathbf{u}_k + \boldsymbol{\epsilon}_{k,s}$$

where:
- $\mathbf{u}_k \sim \mathcal{N}_p(\mathbf{0}, \rho\boldsymbol{\Sigma})$ represents center-level shared frailties,
- $\boldsymbol{\epsilon}_{k,s} \sim \mathcal{N}_p(\mathbf{0}, (1-\rho)\boldsymbol{\Sigma})$ captures subject-level residual error,
- $\rho \in (0, 1)$ governs intra-cluster institutional correlation,
- $\boldsymbol{\Sigma}$ captures cross-endpoint contemporaneous dependence.

Through an exact stochastic factorization (SFE), the likelihood avoids high-dimensional truncated multivariate Gaussian integrals, reducing cluster-level evaluations to two-dimensional Gauss-Hermite quadrature and closed-form CM updates with a Sherman-Morrison 1D profile search for $\rho$.

---

## Repository Structure

```
mvlnc-aft/
├── demo.R                      # End-to-end demo runnable on laptop in < 60s
├── README.md                   # Repository overview and instructions
├── LICENSE                     # MIT open-source license
├── R/                          # Modular core routines (strictly <= 80 chars)
│   ├── fit_mvlnc.R             # Exact ECM estimator with 2D GH quadrature
│   ├── simulate_mvlnc.R        # Clustered survival data simulator with censoring
│   ├── residuals_mvlnc.R       # Randomized-normal residual diagnostics (Eq. 16)
│   └── utils_mvlnc.R           # S3 methods, summaries, and Time Ratio conversions
├── data/                       # Prepared data files
│   ├── Kidney_Prepared_Data_reg1.rds   # OPTN Region 1 transplant registry (K=16, N=8,730)
│   └── exploratory_marginal_qq_curves.csv # 20 randomized-normal Q-Q draws (7,960 rows)
├── figures/                    # Reproduction scripts and publication figures
│   ├── plot_ragged_observation_map.R   # Generates Figure 2 (ragged observation map)
│   ├── plot_residual_qq.R              # Generates Figure 3 (marginal randomized Q-Q)
│   ├── figure1_simulation_boxplots.pdf # Figure 1 (Monte Carlo boxplots)
│   ├── figure2_ragged_observation_map.pdf # Figure 2
│   └── figure3_residual_qq.pdf         # Figure 3
├── tables/                     # Standalone compilable LaTeX table documents & PDFs
│   ├── Table1_MLE.tex          # Table 1: Application MLEs & bootstrap CIs
│   ├── Table1_MLE.pdf          # 1-page compilable PDF
│   ├── Table2_Simulation.tex   # Table 2: Parameter recovery simulation results
│   ├── Table2_Simulation.pdf   # 1-page compilable PDF
│   ├── WebTable_Misspecification.tex # Web Table 1: Covariance misspecification study
│   └── WebTable_Misspecification.pdf # 1-page compilable PDF
├── simulation/                 # Simulation results and table generation
│   ├── reproduce_tables.R      # Generates standalone .tex files from CSVs
│   └── results/                # Precomputed Monte Carlo CSV and RDS summaries
│       ├── Master_Simulation_Table1.csv
│       ├── Master_Misspecification_Table.csv
│       └── Region1_Bootstrap_SE_Summary_Table.csv
└── hpc/                        # Cluster batch scripts and documentation
    ├── README.md               # Details on multi-core HPC memory reservation
    ├── submit_region1_application.sh # Slurm batch script for Region 1 fit
    └── submit_bootstrap_array.sh     # Slurm array script for B=100 bootstrap replicates
```

---

## Getting Started

### Prerequisites

The package requires **R (>= 4.0.0)** and the following CRAN packages:

```r
install.packages(c("Matrix", "fastGHQuad", "MomTrunc", "mvtnorm", "ggplot2", "patchwork"))
```

### Running the Quickstart Demo

A complete demonstration of synthetic data generation, Exact ECM estimation, Time Ratio interpretation, and randomized quantile residual diagnostics is provided in `demo.R`:

```bash
Rscript demo.R
```

On a standard personal laptop, the demo executes sequentially in **under 10 seconds** using **less than 100 MB of RAM**.

---

## Fitting Real Transplant Registry Data

To fit the clustered MVLNC model to the New England kidney transplant registry ($K = 16$ centers, $N = 8{,}730$ patients, $p = 2$ endpoints, $r = 24$ covariates):

```r
source("R/fit_mvlnc.R")
source("R/utils_mvlnc.R")

# Load prepared registry dataset
dat <- readRDS("data/Kidney_Prepared_Data_reg1.rds")

# Fit the model via Exact ECM (single core laptop execution)
fit <- fit_mvlnc(
  Y = dat$dados_list,
  cc = dat$cc_list,
  X = dat$X_list,
  Q_pts = 5,
  max_iter = 100,
  tol = 1e-4,
  n_cores = 1,
  verbose = TRUE
)

# Print parameter estimates and clinical summaries
print(fit)
summary(fit)
```

---

## Reproducing Figures and Tables

### Figures

To reproduce the publication figures:

```bash
# Figure 2: Ragged observation map across 16 centers
Rscript figures/plot_ragged_observation_map.R

# Figure 3: Marginal randomized-normal Q-Q diagnostics
Rscript figures/plot_residual_qq.R
```

Outputs are saved as vector PDF files directly in `figures/`.

### Standalone LaTeX Tables

To regenerate the standalone LaTeX table documents from precomputed simulation summaries:

```bash
Rscript simulation/reproduce_tables.R
```

Each table file in `tables/` is a self-contained, standalone LaTeX document. To compile them to single-page PDFs:

```bash
cd tables
pdflatex Table1_MLE.tex
pdflatex Table2_Simulation.tex
pdflatex WebTable_Misspecification.tex
```

---

## High-Performance Computing (HPC)

For large-scale simulations ($R = 1{,}200$ factorial fits) and full-scale cluster bootstrap standard errors ($B = 100$ resamples), Slurm job batch scripts are provided in `hpc/`. See [`hpc/README.md`](hpc/README.md) for execution details and memory considerations.

---

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
