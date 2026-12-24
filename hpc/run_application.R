# Fit the MVLNC model to the prepared OPTN Region 1 transplant dataset.
suppressPackageStartupMessages({
  library(Matrix)
  library(fastGHQuad)
  library(MomTrunc)
  library(mvtnorm)
})

repo_dir <- if (dir.exists("R")) "." else ".."
source(file.path(repo_dir, "R", "fit_mvlnc.R"))
source(file.path(repo_dir, "R", "utils_mvlnc.R"))

data_path <- file.path(repo_dir, "data", "Kidney_Prepared_Data_reg1.rds")
out_path <- file.path(
  repo_dir, "simulation", "results", "Region1_Fitted_MLE.rds"
)

dat <- readRDS(data_path)
n_k <- vapply(dat$dados_list, ncol, integer(1))
ord <- order(n_k, decreasing = TRUE)

Y_list <- dat$dados_list[ord]
cc_list <- dat$cc_list[ord]
X_list <- dat$X_list[ord]

# Adjust core count as needed (uses Slurm allocation or physical cores - 1)
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (!is.na(slurm_cpus) && slurm_cpus >= 1L) {
  slurm_cpus
} else {
  default_n_cores()
}

t0 <- Sys.time()
fit <- fit_mvlnc(
  Y = Y_list,
  cc = cc_list,
  X = X_list,
  Q_pts = 9L,
  max_iter = 200L,
  tol = 1e-4,
  n_cores = n_cores,
  verbose = TRUE
)
elapsed_mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

out <- list(
  method = "MVLNC-ECM",
  region = 1L,
  B = fit$B,
  Sigma = fit$Sigma,
  rho = fit$rho,
  loglik = fit$loglik,
  iter = fit$iterations,
  converged = fit$converged,
  covariate_names = dat$covariate_names,
  centers = dat$centers[ord],
  n_k_vec = n_k[ord],
  d_k_vec = vapply(cc_list, sum, numeric(1)),
  total_time_mins = elapsed_mins,
  history = fit$history
)

saveRDS(out, out_path)
cat(sprintf("Saved fitted MLE to %s (%.1f mins)\n", out_path, elapsed_mins))
