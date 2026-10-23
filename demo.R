# ==============================================================================
# End-to-End Demonstration of the Clustered MVLNC Survival Model
# Author: Aditya V. Sett
# Description: Demonstrates data simulation, model fitting via Exact ECM,
#              Time Ratio calculation, and randomized-normal residual
#              diagnostics on a personal laptop in under 60 seconds.
# ==============================================================================

# Ensure required libraries are installed and loaded
required_packages <- c("Matrix", "fastGHQuad", "MomTrunc", "mvtnorm")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required. Run install.packages('%s').",
                 pkg, pkg))
  }
}

# Source modular package routines
source(file.path("R", "fit_mvlnc.R"))
source(file.path("R", "simulate_mvlnc.R"))
source(file.path("R", "residuals_mvlnc.R"))
source(file.path("R", "utils_mvlnc.R"))

cat("==================================================================\n")
cat("MVLNC Model Demonstration: Simulation, Estimation & Diagnostics\n")
cat("==================================================================\n\n")

# ------------------------------------------------------------------------------
# STEP 1: SIMULATE CLUSTERED MATRIX-VARIATE LOG-NORMAL SURVIVAL DATA
# ------------------------------------------------------------------------------
cat("Step 1: Simulating clustered dataset with right-censoring...\n")
# Synthetic cohort: K = 5 centers with ragged cluster sizes, 25% censoring
cluster_sizes <- c(120, 80, 50, 30, 20)  # Total N = 300 patients
sim <- simulate_mvlnc(
  K = length(cluster_sizes),
  n_k = cluster_sizes,
  rho = 0.10,
  p_c = 0.25,
  seed = 2026
)

cat(sprintf("  Clusters (K):           %d\n", sim$K))
cat(sprintf("  Total Subjects (N):     %d\n", sim$N))
cat(sprintf("  Cluster Sizes (n_k):    %s\n", paste(sim$n_k, collapse = ", ")))
cat(sprintf("  Empirical Censoring:    %.1f%%\n\n", 100 * sim$censoring_rate))

# ------------------------------------------------------------------------------
# STEP 2: FIT MVLNC MODEL VIA EXACT ECM (Gauss-Hermite Quadrature Q = 5)
# ------------------------------------------------------------------------------
cat("Step 2: Fitting model via Exact ECM on a single CPU core...\n")
fit_start <- Sys.time()
fit <- fit_mvlnc(
  Y = sim$Y,
  cc = sim$cc,
  X = sim$X,
  Q_pts = 5,
  max_iter = 50,
  tol = 1e-4,
  n_cores = 1,
  verbose = TRUE
)
fit_runtime <- as.numeric(difftime(Sys.time(), fit_start, units = "secs"))
cat(sprintf("Model fitting completed in %.1f seconds!\n\n", fit_runtime))

# ------------------------------------------------------------------------------
# STEP 3: INSPECT PARAMETER ESTIMATES & TIME RATIOS
# ------------------------------------------------------------------------------
cat("Step 3: Model parameter estimates and clinical summaries:\n")
print(fit)
summary(fit)

# Compare estimates with true generative parameters
cat("Parameter Recovery Evaluation:\n")
cat(sprintf("  True rho:  %.4f | Estimated rho:  %.4f (Bias: %+.4f)\n",
            sim$params$rho, fit$rho, fit$rho - sim$params$rho))
cat(sprintf("  Frobenius Error ||B_hat - B_0||:     %.4f\n",
            norm(fit$B - sim$params$B, type = "F")))
cat(sprintf("  Frobenius Error ||Sigma_hat - S_0||: %.4f\n\n",
            norm(fit$Sigma - sim$params$Sigma, type = "F")))

# ------------------------------------------------------------------------------
# STEP 4: COMPUTE MARGINAL RANDOMIZED-NORMAL RESIDUAL DIAGNOSTICS
# ------------------------------------------------------------------------------
cat("Step 4: Evaluating randomized-normal residual diagnostics...\n")
res <- residuals_mvlnc(
  fit = fit,
  Y = sim$Y,
  cc = sim$cc,
  X = sim$X,
  n_draws = 10,
  seed = 42
)

cat("  Residual diagnostic evaluation successful!\n")
cat(sprintf("  Endpoint 1 (Allograft) - Mean: %.3f, SD: %.3f\n",
            mean(res$residuals[[1]]), sd(res$residuals[[1]])))
cat(sprintf("  Endpoint 2 (Mortality) - Mean: %.3f, SD: %.3f\n\n",
            mean(res$residuals[[2]]), sd(res$residuals[[2]])))

# ------------------------------------------------------------------------------
# STEP 5: FITTING REAL OPTN REGION 1 TRANSPLANT DATA (OPTIONAL)
# ------------------------------------------------------------------------------
real_data_path <- file.path("data", "Kidney_Prepared_Data_reg1.rds")
if (file.exists(real_data_path)) {
  cat("------------------------------------------------------------------\n")
  cat("OPTN Region 1 Registry Data is available in data/:\n")
  cat("  To fit the full New England registry (K=16, N=8,730 recipients):\n")
  cat("    real_data <- readRDS('data/Kidney_Prepared_Data_reg1.rds')\n")
  cat("    fit_real  <- fit_mvlnc(real_data$dados_list, real_data$cc_list,\n")
  cat("                           real_data$X_list, Q_pts = 5, n_cores = 1)\n")
  cat("------------------------------------------------------------------\n")
}

cat("\nDemo executed successfully!\n")
