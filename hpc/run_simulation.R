# Run parameter recovery Monte Carlo scenario (1..12).
suppressPackageStartupMessages({
  library(Matrix)
  library(fastGHQuad)
  library(MomTrunc)
  library(mvtnorm)
})

repo_dir <- if (dir.exists("R")) "." else ".."
source(file.path(repo_dir, "R", "fit_mvlnc.R"))
source(file.path(repo_dir, "R", "simulate_mvlnc.R"))

args <- commandArgs(trailingOnly = TRUE)
raw_id <- Sys.getenv("SLURM_ARRAY_TASK_ID")
scenario_id <- if (nzchar(raw_id)) as.integer(raw_id) else 1L
Q_pts <- 9L
R_reps <- 100L

for (arg in args) {
  if (grepl("^--scenario=", arg)) {
    scenario_id <- as.integer(sub("^--scenario=", "", arg))
  } else if (grepl("^--qpts=", arg)) {
    Q_pts <- as.integer(sub("^--qpts=", "", arg))
  } else if (grepl("^--reps=", arg)) {
    R_reps <- as.integer(sub("^--reps=", "", arg))
  }
}

# Adjust core count as needed
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (!is.na(slurm_cpus) && slurm_cpus >= 1L) {
  slurm_cpus
} else {
  default_n_cores()
}

grid <- data.frame(
  scenario_id = 1:12,
  K = c(rep(c(15L, 30L, 60L), each = 3L), c(15L, 30L, 60L)),
  p_c = c(rep(c(0.15, 0.35, 0.60), times = 3L), c(0.0, 0.0, 0.0))
)
scen <- grid[grid$scenario_id == scenario_id, ]
if (nrow(scen) != 1L) stop("scenario_id must be between 1 and 12.")

out_dir <- file.path(repo_dir, "hpc", "sim_results")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

for (rep_id in seq_len(R_reps)) {
  sim <- simulate_mvlnc(
    K = scen$K,
    rho = 0.10,
    p_c = scen$p_c,
    seed = 10000L * scenario_id + rep_id
  )
  t0 <- Sys.time()
  fit <- fit_mvlnc(
    Y = sim$Y,
    cc = sim$cc,
    X = sim$X,
    Q_pts = Q_pts,
    max_iter = 200L,
    tol = 1e-4,
    n_cores = n_cores,
    verbose = FALSE
  )
  elapsed_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  res <- list(
    scenario_id = scenario_id,
    rep_id = rep_id,
    K = scen$K,
    p_c_target = scen$p_c,
    p_c_emp = sim$censoring_rate,
    N_total = sim$N,
    max_cens_dim = max(vapply(sim$cc, sum, integer(1))),
    B_hat = fit$B,
    Sigma_hat = fit$Sigma,
    rho_hat = fit$rho,
    r12_hat = fit$Sigma[1, 2] / sqrt(fit$Sigma[1, 1] * fit$Sigma[2, 2]),
    B_true = sim$params$B,
    Sigma_true = sim$params$Sigma,
    rho_true = sim$params$rho,
    r12_true = sim$params$Sigma[1, 2] /
      sqrt(sim$params$Sigma[1, 1] * sim$params$Sigma[2, 2]),
    n_iters = fit$iterations,
    final_diff = tail(fit$history$max_diff, 1L),
    converged = fit$converged,
    runtime_sec = elapsed_secs
  )
  out_file <- file.path(
    out_dir, sprintf("sim_fit_scen_%d_rep_%03d.rds", scenario_id, rep_id)
  )
  saveRDS(res, out_file)
  cat(sprintf("Scenario %2d | Rep %3d/%3d | Conv=%s | %.1fs\n",
              scenario_id, rep_id, R_reps, fit$converged, elapsed_secs))
}
