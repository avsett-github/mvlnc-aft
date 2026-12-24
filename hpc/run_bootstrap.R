# Run a single nonparametric cluster bootstrap replicate for OPTN Region 1.
suppressPackageStartupMessages({
  library(Matrix)
  library(fastGHQuad)
  library(MomTrunc)
  library(mvtnorm)
})

repo_dir <- if (dir.exists("R")) "." else ".."
source(file.path(repo_dir, "R", "fit_mvlnc.R"))

raw_id <- Sys.getenv("SLURM_ARRAY_TASK_ID")
task_id <- if (nzchar(raw_id)) as.integer(raw_id) else 1L
set.seed(20260923L + task_id * 1000L)

# Adjust core count as needed
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (!is.na(slurm_cpus) && slurm_cpus >= 1L) {
  slurm_cpus
} else {
  default_n_cores()
}

dat <- readRDS(file.path(repo_dir, "data", "Kidney_Prepared_Data_reg1.rds"))
mle <- readRDS(file.path(
  repo_dir, "simulation", "results", "Region1_Fitted_MLE.rds"
))

K_orig <- length(dat$dados_list)
idx <- sample.int(K_orig, size = K_orig, replace = TRUE)
n_k_boot <- vapply(dat$dados_list[idx], ncol, integer(1))
ord <- order(n_k_boot, decreasing = TRUE)

Y_boot <- dat$dados_list[idx][ord]
cc_boot <- dat$cc_list[idx][ord]
X_boot <- dat$X_list[idx][ord]

init_mle <- list(B = mle$B, Sigma = mle$Sigma, rho = mle$rho)
t0 <- Sys.time()
fit <- fit_mvlnc(
  Y = Y_boot,
  cc = cc_boot,
  X = X_boot,
  Q_pts = 9L,
  max_iter = 200L,
  tol = 1e-4,
  n_cores = n_cores,
  init = init_mle,
  verbose = TRUE
)
elapsed_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

out_dir <- file.path(repo_dir, "hpc", "boot_results")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, sprintf("boot_rep_%03d.rds", task_id))

saveRDS(list(
  rep_id = task_id,
  boot_indices = idx,
  B = fit$B,
  Sigma = fit$Sigma,
  rho = fit$rho,
  r12 = fit$Sigma[1, 2] / sqrt(fit$Sigma[1, 1] * fit$Sigma[2, 2]),
  iterations = fit$iterations,
  converged = fit$converged,
  runtime_sec = elapsed_secs
), out_file)

cat(sprintf("Completed bootstrap replicate %03d in %.1fs\n",
            task_id, elapsed_secs))
