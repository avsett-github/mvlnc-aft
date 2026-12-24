# Synthetic data generator for clustered MVLNC survival data.

#' Simulate Clustered Matrix-Variate Log-Normal Censored Survival Data
#'
#' Generates paired survival outcomes across K centers with unequal sizes,
#' fixed covariates, exchangeable center correlation rho, and calibrated
#' independent exponential right-censoring.
#'
#' @param K integer number of centers (default: 15)
#' @param n_k optional integer vector of cluster sizes of length K
#' @param B optional p x r regression coefficient matrix
#' @param Sigma optional p x p covariance matrix
#' @param rho scalar intra-cluster correlation parameter (default: 0.10)
#' @param p_c scalar target right-censoring proportion in [0, 1) (default: 0.25)
#' @param seed optional random seed for reproducibility
#' @return List containing Y, cc, X, Y_true, u, params, n_k, K, N,
#'   censoring_rate
simulate_mvlnc <- function(K = 15,
                           n_k = NULL,
                           B = NULL,
                           Sigma = NULL,
                           rho = 0.10,
                           p_c = 0.25,
                           seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  p <- 2L
  if (is.null(B)) {
    B <- matrix(
      c(2.00, -0.30, -0.50,
        2.50, -0.45, -0.25),
      nrow = 2L, ncol = 3L, byrow = TRUE
    )
  }
  r <- ncol(B)

  if (is.null(Sigma)) {
    Sigma <- matrix(c(1.00, 0.50, 0.50, 0.80), nrow = 2L, ncol = 2L)
  }

  # Ragged hospital-scale cluster sizes when n_k is omitted
  if (is.null(n_k)) {
    sim_nk <- round(exp(stats::rnorm(K, mean = 5.80, sd = 0.85)))
    sim_nk <- pmin(pmax(sim_nk, 25L), 1500L)
    if (max(sim_nk) < 1000L) sim_nk[which.max(sim_nk)] <- 1250L
    if (K >= 30L && sum(sim_nk >= 1000L) < 2L) {
      ord <- order(sim_nk, decreasing = TRUE)
      sim_nk[ord[2L]] <- 1050L
    }
    n_k <- sort(sim_nk, decreasing = TRUE)
  } else if (length(n_k) != K) {
    stop("Length of n_k must equal K.")
  }

  N_total <- sum(n_k)

  X_list <- vector("list", K)
  for (k in seq_len(K)) {
    nk <- n_k[k]
    X_k <- matrix(0, nrow = r, ncol = nk)
    X_k[1L, ] <- 1.0
    if (r >= 2L) X_k[2L, ] <- stats::rnorm(nk, mean = 0, sd = 1)
    if (r >= 3L) X_k[3L, ] <- stats::rbinom(nk, size = 1L, prob = 0.4)
    if (r > 3L) {
      for (j in 4:r) X_k[j, ] <- stats::rnorm(nk)
    }
    X_list[[k]] <- X_k
  }

  Var_u <- rho * Sigma
  eig_u <- eigen(Var_u, symmetric = TRUE)
  L_u <- eig_u$vectors %*% diag(sqrt(pmax(eig_u$values, 1e-8)), p, p)

  Sigma_e <- (1 - rho) * Sigma
  eig_e <- eigen(Sigma_e, symmetric = TRUE)
  L_e <- eig_e$vectors %*% diag(sqrt(pmax(eig_e$values, 1e-8)), p, p)

  Y_true_list <- vector("list", K)
  u_mat <- matrix(0, nrow = p, ncol = K)
  for (k in seq_len(K)) {
    nk <- n_k[k]
    u_k <- as.vector(L_u %*% stats::rnorm(p))
    u_mat[, k] <- u_k
    Z_k <- matrix(stats::rnorm(p * nk), nrow = p, ncol = nk)
    E_k <- L_e %*% Z_k
    Y_true_list[[k]] <- B %*% X_list[[k]] +
      matrix(u_k, nrow = p, ncol = nk) + E_k
  }

  # Calibrate exponential censoring rate via deterministic unit draws
  lambda_c <- 0
  if (p_c > 0) {
    all_T <- exp(unlist(Y_true_list))
    c_unit <- stats::rexp(length(all_T), rate = 1)
    cens_root_fn <- function(rate_param) {
      mean(all_T > (c_unit / rate_param)) - p_c
    }
    opt_cens <- stats::uniroot(cens_root_fn, lower = 1e-6, upper = 1000)
    lambda_c <- opt_cens$root
  }

  Y_obs_list <- vector("list", K)
  cc_list <- vector("list", K)
  total_cens <- 0L

  for (k in seq_len(K)) {
    nk <- n_k[k]
    if (p_c > 0) {
      T_k <- exp(Y_true_list[[k]])
      C_k <- matrix(stats::rexp(p * nk, rate = lambda_c), nrow = p, ncol = nk)
      cc_k <- ifelse(T_k > C_k, 1L, 0L)
      T_obs_k <- ifelse(T_k > C_k, C_k, T_k)
      Y_obs_list[[k]] <- log(T_obs_k)
    } else {
      cc_k <- matrix(0L, nrow = p, ncol = nk)
      Y_obs_list[[k]] <- Y_true_list[[k]]
    }
    cc_list[[k]] <- cc_k
    total_cens <- total_cens + sum(cc_k)
  }

  list(
    Y = Y_obs_list,
    cc = cc_list,
    X = X_list,
    Y_true = Y_true_list,
    u = u_mat,
    params = list(
      B = B,
      Sigma = Sigma,
      rho = rho,
      p_c = p_c,
      lambda_c = lambda_c
    ),
    n_k = n_k,
    K = K,
    N = N_total,
    censoring_rate = total_cens / (p * N_total)
  )
}
