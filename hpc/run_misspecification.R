# Run covariance non-separability misspecification scenario (1..3).
suppressPackageStartupMessages({
  library(Matrix)
  library(fastGHQuad)
  library(MomTrunc)
  library(mvtnorm)
})

repo_dir <- if (dir.exists("R")) "." else ".."
source(file.path(repo_dir, "R", "fit_mvlnc.R"))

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

deltas <- c(0.0, 0.5, 1.0)
if (!(scenario_id %in% 1:3)) stop("scenario_id must be 1, 2, or 3.")
delta_val <- deltas[scenario_id]

K_val <- 30L
pc_target <- 0.35
B_true <- matrix(c(2.00, -0.30, -0.50, 2.50, -0.45, -0.25), 2L, 3L, TRUE)
Sigma_true <- matrix(c(1.00, 0.50, 0.50, 0.80), 2L, 2L)
A_0 <- 0.10 * Sigma_true
A_1 <- matrix(c(0.05, 0.00, 0.00, 0.15), 2L, 2L)
A_delta <- (1 - delta_val) * A_0 + delta_val * A_1
E_delta <- Sigma_true - A_delta

set.seed(1000L * 5L + 42L)
sim_nk <- round(exp(stats::rnorm(K_val, mean = 5.80, sd = 0.85)))
sim_nk <- pmin(pmax(sim_nk, 25L), 1500L)
if (max(sim_nk) < 1000L) sim_nk[which.max(sim_nk)] <- 1250L
if (sum(sim_nk >= 1000L) < 2L) {
  sim_nk[order(sim_nk, decreasing = TRUE)[2L]] <- 1050L
}
n_k_vec <- sort(sim_nk, decreasing = TRUE)

X_list <- lapply(n_k_vec, function(nk) {
  rbind(1.0, stats::rnorm(nk, 0, 1), stats::rbinom(nk, 1L, 0.4))
})

eig_A <- eigen(A_delta, symmetric = TRUE)
eig_E <- eigen(E_delta, symmetric = TRUE)
L_A <- eig_A$vectors %*% diag(sqrt(pmax(eig_A$values, 1e-8)), 2L, 2L)
L_E <- eig_E$vectors %*% diag(sqrt(pmax(eig_E$values, 1e-8)), 2L, 2L)

out_dir <- file.path(repo_dir, "hpc", "misspec_results")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

for (rep_id in seq_len(R_reps)) {
  set.seed(50000L * scenario_id + rep_id)
  Y_true <- vector("list", K_val)
  for (k in seq_len(K_val)) {
    nk <- n_k_vec[k]
    u_k <- as.vector(L_A %*% stats::rnorm(2L))
    E_k <- L_E %*% matrix(stats::rnorm(2L * nk), nrow = 2L, ncol = nk)
    Y_true[[k]] <- B_true %*% X_list[[k]] + matrix(u_k, 2L, nk) + E_k
  }

  all_T <- exp(unlist(Y_true))
  c_unit <- stats::rexp(length(all_T), rate = 1)
  lambda_c <- stats::uniroot(function(r) mean(all_T > (c_unit / r)) - pc_target,
                             lower = 1e-6, upper = 1000)$root

  Y_obs <- vector("list", K_val)
  cc_list <- vector("list", K_val)
  for (k in seq_len(K_val)) {
    T_k <- exp(Y_true[[k]])
    C_k <- matrix(stats::rexp(2L * n_k_vec[k], rate = lambda_c), 2L, n_k_vec[k])
    cc_k <- ifelse(T_k > C_k, 1L, 0L)
    Y_obs[[k]] <- log(ifelse(T_k > C_k, C_k, T_k))
    cc_list[[k]] <- cc_k
  }

  t0 <- Sys.time()
  fit <- fit_mvlnc(
    Y = Y_obs, cc = cc_list, X = X_list,
    Q_pts = Q_pts, max_iter = 200L, tol = 1e-4,
    n_cores = n_cores, verbose = FALSE
  )
  elapsed_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  A_hat <- fit$rho * fit$Sigma
  E_hat <- (1 - fit$rho) * fit$Sigma
  res <- list(
    scenario_id = scenario_id,
    rep_id = rep_id,
    delta = delta_val,
    B_hat = fit$B,
    Sigma_hat = fit$Sigma,
    rho_hat = fit$rho,
    frob_B = sqrt(sum((fit$B - B_true)^2)),
    frob_Sigma = sqrt(sum((fit$Sigma - Sigma_true)^2)),
    frob_A = sqrt(sum((A_hat - A_delta)^2)),
    frob_E = sqrt(sum((E_hat - E_delta)^2)),
    iters = fit$iterations,
    runtime_sec = elapsed_secs
  )
  saveRDS(res, file.path(
    out_dir, sprintf("mis_fit_scen_%d_rep_%d.rds", scenario_id, rep_id)
  ))
}
