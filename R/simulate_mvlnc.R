# ==============================================================================
# Simulation Generator for Clustered Matrix-Variate Log-Normal Censored Data
# Author: Aditya V. Sett
# Description: Generates synthetic datasets under the MVLNC data generating
#              process with ragged cluster sizes, fixed/random covariates,
#              and calibrated right-censoring rates.
# ==============================================================================

#' Simulate Clustered Matrix-Variate Log-Normal Censored Survival Data
#'
#' Generates synthetic survival data for K clusters and p = 2 correlated
#' endpoints under matrix-variate log-normal distribution with random cluster
#' effects and independent right-censoring.
#'
#' @param K integer, number of clusters/centers (default: 15)
#' @param n_k integer vector of length K with cluster sizes. If NULL, sizes are
#'   drawn from a log-normal distribution calibrated to hospital registries
#'   (default: NULL)
#' @param B numeric matrix (p x r) of regression coefficients. If NULL, default
#'   2 x 3 simulation parameters from the manuscript are used (default: NULL)
#' @param Sigma numeric matrix (p x p) of residual covariance. If NULL, default
#'   covariance matrix from the manuscript is used (default: NULL)
#' @param rho numeric scalar, intra-cluster correlation parameter
#'   (default: 0.10)
#' @param p_c numeric scalar, target right-censoring proportion in [0, 1)
#'   (default: 0.25)
#' @param seed integer, optional random seed for reproducibility (default: NULL)
#'
#' @return A list containing:
#'   \item{Y}{List of K matrices (p x n_k) of observed log-survival times}
#'   \item{cc}{List of K matrices (p x n_k) of censoring indicators
#'     (1 = censored, 0 = observed)}
#'   \item{X}{List of K matrices (r x n_k) of covariate design matrices}
#'   \item{Y_true}{List of K matrices (p x n_k) of uncensored latent log-times}
#'   \item{u}{Matrix (p x K) of latent cluster random effects}
#'   \item{params}{List containing true simulation parameters
#'     (B, Sigma, rho, p_c, lambda_c)}
#'   \item{n_k}{Vector of cluster sizes}
#'   \item{K}{Number of clusters}
#'   \item{N}{Total sample size across all clusters}
#'   \item{censoring_rate}{Observed empirical censoring proportion}
#' @export
simulate_mvlnc <- function(K = 15,
                           n_k = NULL,
                           B = NULL,
                           Sigma = NULL,
                           rho = 0.10,
                           p_c = 0.25,
                           seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  p <- 2

  # Default regression coefficients (p = 2, r = 3)
  if (is.null(B)) {
    B <- matrix(c(
      2.00, -0.30, -0.50,  # Endpoint 1: Allograft Longevity
      2.50, -0.45, -0.25   # Endpoint 2: Patient Survival
    ), nrow = 2, ncol = 3, byrow = TRUE)
  }
  r <- ncol(B)

  # Default covariance matrix
  if (is.null(Sigma)) {
    Sigma <- matrix(c(
      1.00, 0.50,
      0.50, 0.80
    ), nrow = 2, ncol = 2)
  }

  # Validate cluster sizes
  if (is.null(n_k)) {
    sim_nk <- round(exp(stats::rnorm(K, mean = 5.80, sd = 0.85)))
    sim_nk <- pmax(sim_nk, 25)
    sim_nk <- pmin(sim_nk, 1500)
    if (max(sim_nk) < 1000) sim_nk[which.max(sim_nk)] <- 1250
    n_k <- sort(sim_nk, decreasing = TRUE)
  } else {
    if (length(n_k) != K) {
      stop("Length of n_k must equal K.")
    }
  }

  N_total <- sum(n_k)

  # Covariate matrices: Intercept, continuous N(0, 1), binary Bern(0.4)
  X_list <- vector("list", K)
  for (k in 1:K) {
    nk <- n_k[k]
    X_k <- matrix(0, nrow = r, ncol = nk)
    X_k[1, ] <- 1.0
    if (r >= 2) X_k[2, ] <- stats::rnorm(nk, mean = 0, sd = 1)
    if (r >= 3) X_k[3, ] <- stats::rbinom(nk, size = 1, prob = 0.4)
    if (r > 3) {
      for (j in 4:r) X_k[j, ] <- stats::rnorm(nk)
    }
    X_list[[k]] <- X_k
  }

  # Factorization matrices
  Var_u <- rho * Sigma
  eig_u <- eigen(Var_u, symmetric = TRUE)
  L_u <- eig_u$vectors %*% diag(sqrt(pmax(eig_u$values, 1e-8)), 2, 2)

  Sigma_e <- (1 - rho) * Sigma
  eig_e <- eigen(Sigma_e, symmetric = TRUE)
  L_e <- eig_e$vectors %*% diag(sqrt(pmax(eig_e$values, 1e-8)), 2, 2)

  # Generate latent survival times
  Y_true_list <- vector("list", K)
  u_mat <- matrix(0, nrow = p, ncol = K)

  for (k in 1:K) {
    nk <- n_k[k]
    u_k <- as.vector(L_u %*% stats::rnorm(p))
    u_mat[, k] <- u_k
    Z_k <- matrix(stats::rnorm(p * nk), nrow = p, ncol = nk)
    E_k <- L_e %*% Z_k
    Y_true_list[[k]] <- B %*% X_list[[k]] +
      matrix(u_k, nrow = p, ncol = nk) + E_k
  }

  # Right-censoring calibration
  lambda_c <- 0
  if (p_c > 0) {
    all_T <- exp(unlist(Y_true_list))
    cens_root_fn <- function(rate_param) {
      C_sim <- stats::rexp(length(all_T), rate = rate_param)
      mean(all_T > C_sim) - p_c
    }
    opt_cens <- stats::uniroot(cens_root_fn, lower = 1e-6, upper = 1000)
    lambda_c <- opt_cens$root
  }

  # Apply right-censoring
  Y_obs_list <- vector("list", K)
  cc_list    <- vector("list", K)
  total_cens <- 0

  for (k in 1:K) {
    nk <- n_k[k]
    if (p_c > 0) {
      T_k <- exp(Y_true_list[[k]])
      C_k <- matrix(stats::rexp(p * nk, rate = lambda_c),
                    nrow = p, ncol = nk)
      cc_k <- ifelse(T_k > C_k, 1, 0)
      T_obs_k <- ifelse(T_k > C_k, C_k, T_k)
      Y_obs_list[[k]] <- log(T_obs_k)
    } else {
      cc_k <- matrix(0, nrow = p, ncol = nk)
      Y_obs_list[[k]] <- Y_true_list[[k]]
    }
    cc_list[[k]] <- cc_k
    total_cens <- total_cens + sum(cc_k)
  }

  emp_cens_prop <- total_cens / (p * N_total)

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
    censoring_rate = emp_cens_prop
  )
}
