# mvlnc-aft

**Matrix-Variate Log-Normal Regression for Correlated Right-Censored Survival Data under Ragged Institutional Dimensions**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-%3E%3D%204.0.0-blue.svg)](https://www.r-project.org/)

This repository accompanies the manuscript:

> **"A Matrix-Variate Log-Normal Regression Framework for Correlated Right-Censored Survival Data: Application to Kidney Transplantation"**
> *Statistica Sinica* (Submitted).

---

## Model Formulation

Let $`\boldsymbol{\mathcal{T}}_k = (T_{k,j,s}) \in \mathbb{R}_+^{p \times n_k}`$ denote the matrix of $`p`$ correlated survival times across $`n_k`$ subjects in center $`k \in \{1, \dots, K\}`$, with possibly unequal center sizes $`n_1, \dots, n_K`$. On the logarithmic scale $`\boldsymbol{\mathcal{Y}}_k = \log \boldsymbol{\mathcal{T}}_k \in \mathbb{R}^{p \times n_k}`$, given covariate matrices $`\mathbf{X}_k \in \mathbb{R}^{r \times n_k}`$, the clustered matrix-variate log-normal accelerated failure time (AFT) model specifies

$$
\boldsymbol{\mathcal{Y}}_k \sim \mathcal{N}_{p \times n_k}\!\left(\mathbf{B}\mathbf{X}_k,\; \boldsymbol{\Sigma},\; \boldsymbol{\Psi}_k(\rho)\right), \qquad k = 1, \dots, K,
$$

where:
- $`\mathbf{B} \in \mathbb{R}^{p \times r}`$ collects endpoint-specific regression coefficients ($`\exp([\mathbf{B}]_{jm})`$ gives the Time Ratio),
- $`\boldsymbol{\Sigma} \in \mathbb{R}^{p \times p}`$ is the positive definite cross-endpoint residual covariance matrix,
- $`\boldsymbol{\Psi}_k(\rho) = (1 - \rho)\mathbf{I}_{n_k} + \rho\mathbf{1}_{n_k}\mathbf{1}_{n_k}^\top`$ captures exchangeable intra-cluster correlation across subjects within center $`k`$.

Estimation uses an expectation--conditional maximization (ECM) algorithm combining 2D Gauss-Hermite quadrature over center-level random effects with conditional subject-level truncated normal moments, closed-form CM updates for $`\mathbf{B}`$ and $`\boldsymbol{\Sigma}`$, and a 1D Sherman--Morrison profile search for $`\rho`$.

---

## Repository Structure

```text
mvlnc-aft/
|-- demo.R                         # Simulated end-to-end demo (< 15s, 1 core)
|-- README.md                      # Overview and replication guide
|-- LICENSE                        # MIT License
|-- R/                             # Core model, simulation, and diagnostic functions
|   |-- fit_mvlnc.R                # Clustered MVLNC ECM estimator
|   |-- simulate_mvlnc.R           # Clustered survival data generator with censoring
|   |-- residuals_mvlnc.R          # Joint center-level Mahalanobis Q-Q diagnostics
|   +-- utils_mvlnc.R              # S3 methods and natural-scale correlations
|-- data/
|   +-- Kidney_Prepared_Data_reg1.rds # OPTN Region 1 cohort (K = 16, N = 8,730)
|-- figures/                       # Reproducible plotting scripts & vector PDFs
|   |-- plot_simulation_figures.R  # Main Fig 1 & Supplement Figs S1-S6
|   |-- plot_misspecification_figures.R # Main Fig 2 (covariance misspecification)
|   |-- plot_ragged_observation_map.R   # Main Fig 3 (censoring structure map)
|   |-- plot_residual_qq.R         # Main Fig 4 (center Mahalanobis Q-Q)
|   +-- *.pdf                      # 10 publication PDF figures
|-- tables/                        # Standalone Statistica Sinica LaTeX tables & PDFs
|   |-- Table1_Simulation.tex/.pdf # Parameter recovery summary (12 scenarios)
|   |-- Table2_Application_MLE.tex/.pdf # Region 1 MLEs & 95% bootstrap CIs
|   +-- Table_Misspecification.tex/.pdf # Non-separability sensitivity summary
|-- simulation/
|   |-- reproduce_tables.R         # Generates standalone .tex tables from CSVs/RDS
|   +-- results/                   # Compact replicate CSVs and sanitized RDS outputs
|       |-- Simulation_Replicates_Summary.csv
|       |-- Misspecification_Replicates_Summary.csv
|       |-- Master_Simulation_Table1.csv
|       |-- Master_Misspecification_Table.csv
|       |-- Region1_Fitted_MLE.rds
|       |-- Region1_Residual_QQ_Summary.rds
|       |-- Region1_Bootstrap_SE_Summary_Table.csv
|       +-- Region1_Bootstrap_SE_Consolidated_Results.rds
+-- hpc/                           # Slurm batch & R scripts for cluster runs
    |-- README.md
    |-- run_application.R / submit_application.sh
    |-- run_bootstrap.R   / submit_bootstrap_array.sh
    |-- run_simulation.R  / submit_simulation_array.sh
    +-- run_misspecification.R / submit_misspecification.sh
```

---

## Getting Started

### Prerequisites

Requires **R (>= 4.0.0)** and the following CRAN packages:

```r
install.packages(c(
  "Matrix", "fastGHQuad", "MomTrunc", "mvtnorm",
  "TruncatedNormal", "ggplot2", "patchwork", "dplyr", "scales"
))
```

### Quickstart Demo (Simulated Data)

`demo.R` generates synthetic clustered right-censored data via `simulate_mvlnc()`, fits the model with `Q_pts = 5` and `max_iter = 50` on a single core, evaluates natural-scale correlations, and computes center-level Mahalanobis Q-Q residuals in under 15 seconds:

```bash
Rscript demo.R
```

You can also customize the cluster count `K` and target censoring proportion `p_c` in `simulate_mvlnc(K = 15, p_c = 0.35)`.

---

## Fitting Real Transplant Registry Data

To fit the New England kidney transplant registry ($`K = 16`$ centers, $`N = 8{,}730`$ recipients, $`p = 2`$ endpoints, $`r = 24`$ predictors) with the manuscript settings ($`Q = 9`$ quadrature points, 200 max iterations, tolerance $`10^{-4}`$):

```r
source("R/fit_mvlnc.R")
source("R/utils_mvlnc.R")

dat <- readRDS("data/Kidney_Prepared_Data_reg1.rds")

# Defaults to max physical cores minus 1; adjust n_cores as needed
n_cores <- max(1L, parallel::detectCores(logical = FALSE) - 1L, na.rm = TRUE)

fit <- fit_mvlnc(
  Y = dat$dados_list,
  cc = dat$cc_list,
  X = dat$X_list,
  Q_pts = 9,
  max_iter = 200,
  tol = 1e-4,
  n_cores = n_cores,
  verbose = TRUE
)

print(fit)
summary(fit)
```

---

## Reproducing Figures and Tables

### Figures (PDF)

Run from the repository root to regenerate all 10 manuscript and supplementary PDFs:

```bash
Rscript figures/plot_simulation_figures.R
Rscript figures/plot_misspecification_figures.R
Rscript figures/plot_ragged_observation_map.R
Rscript figures/plot_residual_qq.R
```

### Standalone LaTeX Tables

Regenerate all three *Statistica Sinica*-formatted tables programmatically from CSV/RDS summaries and compile them to single-page PDFs:

```bash
Rscript simulation/reproduce_tables.R
cd tables
pdflatex Table1_Simulation.tex
pdflatex Table2_Application_MLE.tex
pdflatex Table_Misspecification.tex
```

---

## High-Performance Computing (HPC)

Large-scale Monte Carlo experiments ($`1{,}200`$ parameter recovery fits and $`300`$ misspecification fits) and $`B = 100`$ cluster bootstrap resamples were executed on Slurm compute nodes. See [`hpc/README.md`](hpc/README.md) for script usage and memory guidelines.

---

## License

Released under the MIT License; see [LICENSE](LICENSE).
