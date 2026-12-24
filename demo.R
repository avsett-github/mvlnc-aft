# Quickstart workflow for the clustered MVLNC survival model using
# synthetic data generated via simulate_mvlnc().

required_packages <- c(
  "Matrix", "fastGHQuad", "MomTrunc", "mvtnorm", "TruncatedNormal"
)
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required. Install it via CRAN.", pkg))
  }
}

source(file.path("R", "fit_mvlnc.R"))
source(file.path("R", "simulate_mvlnc.R"))
source(file.path("R", "residuals_mvlnc.R"))
source(file.path("R", "utils_mvlnc.R"))

cat("------------------------------------------------------------------\n")
cat("MVLNC Model Demonstration: Simulation, Estimation & Diagnostics\n")
cat("------------------------------------------------------------------\n\n")

# 1. Simulate clustered paired survival data (customize K and p_c as needed)
cat("Step 1: Simulating clustered right-censored data...\n")
cluster_sizes <- c(120L, 80L, 50L, 30L, 20L)
sim <- simulate_mvlnc(
  K = length(cluster_sizes),
  n_k = cluster_sizes,
  rho = 0.10,
  p_c = 0.25,
  seed = 2026L
)

cat(sprintf("  Clusters (K):           %d\n", sim$K))
cat(sprintf("  Total Subjects (N):     %d\n", sim$N))
cat(sprintf("  Cluster Sizes (n_k):    %s\n", paste(sim$n_k, collapse = ", ")))
cat(sprintf("  Empirical Censoring:    %.1f%%\n\n", 100 * sim$censoring_rate))

# 2. Fit the model on 1 CPU core with Q = 5 for fast workstation runtime
cat("Step 2: Fitting MVLNC model via ECM (Q = 5, 1 core)...\n")
fit_start <- Sys.time()
fit <- fit_mvlnc(
  Y = sim$Y,
  cc = sim$cc,
  X = sim$X,
  Q_pts = 5L,
  max_iter = 50L,
  tol = 1e-4,
  n_cores = 1L,
  verbose = TRUE
)
fit_secs <- as.numeric(difftime(Sys.time(), fit_start, units = "secs"))
cat(sprintf("Model fitting finished in %.1f seconds.\n\n", fit_secs))

# 3. Summarize estimates and compare to generative parameters
print(fit)
summary(fit)

cat("Parameter Recovery Evaluation:\n")
cat(sprintf("  True rho:  %.4f | Estimated rho:  %.4f (Bias: %+.4f)\n",
            sim$params$rho, fit$rho, fit$rho - sim$params$rho))
cat(sprintf("  Frobenius Error ||B_hat - B_0||:     %.4f\n",
            norm(fit$B - sim$params$B, type = "F")))
cat(sprintf("  Frobenius Error ||Sigma_hat - S_0||: %.4f\n\n",
            norm(fit$Sigma - sim$params$Sigma, type = "F")))

# 4. Evaluate joint center-level Mahalanobis Q-Q residual diagnostics
cat("Step 4: Computing center-level Mahalanobis Q-Q residuals...\n")
res <- residuals_mvlnc(
  fit = fit,
  Y = sim$Y,
  cc = sim$cc,
  X = sim$X,
  n_completions = 25L,
  seed = 20261029L
)

primary_scores <- res$scores[res$primary_completion, ]
cat(sprintf("  Primary completion Z-scores (K = %d): %s\n",
            ncol(res$scores),
            paste(round(primary_scores, 3), collapse = ", ")))
cat(sprintf("  Overall Mean Z: %.3f | Overall SD Z: %.3f\n\n",
            mean(res$scores), stats::sd(res$scores)))

# 5. Reference command for fitting the Region 1 kidney transplant registry
real_data_path <- file.path("data", "Kidney_Prepared_Data_reg1.rds")
if (file.exists(real_data_path)) {
  cat("------------------------------------------------------------------\n")
  cat("Prepared Region 1 registry file detected in data/:\n")
  cat("  dat <- readRDS('data/Kidney_Prepared_Data_reg1.rds')\n")
  cat("  fit_real <- fit_mvlnc(dat$dados_list, dat$cc_list, dat$X_list,\n")
  cat("                        Q_pts = 9, max_iter = 200, tol = 1e-4)\n")
  cat("------------------------------------------------------------------\n")
}
