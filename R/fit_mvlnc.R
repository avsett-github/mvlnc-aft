# ==============================================================================
# Model Fitting for Clustered Matrix-Variate Log-Normal Censored (MVLNC) Models
# Author: Aditya V. Sett
# Description: Exact ECM estimation with 2D Gauss-Hermite quadrature,
#              closed-form regression and covariance updates, and 1D profile
#              optimization for the intra-cluster correlation parameter rho.
# ==============================================================================

#' Numerically stable univariate Gaussian density
#' @param x numeric vector
#' @return numeric vector
dnorm_safe <- function(x) {
  pmax(stats::dnorm(x), 1e-300)
}

#' Numerically stable univariate Gaussian CDF
#' @param x numeric vector
#' @return numeric vector
pnorm_safe <- function(x) {
  pmin(pmax(stats::pnorm(x), 1e-300), 1 - 1e-16)
}

#' Truncated normal first and second moments for single-endpoint conditioning
#' @param mu mean parameter
#' @param sig2 variance parameter
#' @param lower lower truncation bound
#' @param upper upper truncation bound
#' @return numeric vector of length 2: c(mean, variance)
trunc_mom_1d <- function(mu, sig2, lower, upper) {
  sig <- sqrt(pmax(sig2, 1e-10))
  a <- (lower - mu) / sig
  b <- (upper - mu) / sig

  da <- if (is.finite(a)) dnorm_safe(a) else 0
  db <- if (is.finite(b)) dnorm_safe(b) else 0
  pa <- if (is.finite(a)) pnorm_safe(a) else 0
  pb <- if (is.finite(b)) pnorm_safe(b) else 1

  denom <- max(pb - pa, 1e-15)
  ratio <- (da - db) / denom
  e1 <- mu + sig * ratio

  d1 <- if (is.finite(a)) a * da else 0
  d2 <- if (is.finite(b)) b * db else 0
  v1 <- sig2 * (1 + (d1 - d2) / denom - ratio^2)

  c(e1, max(v1, 1e-8))
}

#' Log-density of bivariate normal distribution
#' @param x 2-dimensional vector
#' @param mu 2-dimensional mean vector
#' @param Sigma 2x2 covariance matrix
#' @return scalar log density
log_biv_norm <- function(x, mu, Sigma) {
  diff <- x - mu
  det_s <- Sigma[1, 1] * Sigma[2, 2] - Sigma[1, 2]^2
  if (det_s <= 1e-12) return(-1e10)
  inv_s <- matrix(c(Sigma[2, 2], -Sigma[1, 2],
                    -Sigma[1, 2], Sigma[1, 1]), 2, 2) / det_s
  quad <- sum(diff * (inv_s %*% diff))
  -log(2 * pi) - 0.5 * log(det_s) - 0.5 * quad
}

#' Cluster evaluation step for MVLNC model
#' @param k cluster index
#' @param Y_list list of response matrices
#' @param cc_list list of censoring indicators
#' @param X_list list of design matrices
#' @param n_k_vec vector of cluster sizes
#' @param B_curr current regression coefficient matrix
#' @param Sigma_curr current residual covariance matrix
#' @param rho_curr current intra-cluster correlation scalar
#' @param grid_2d 2D quadrature grid nodes
#' @param weights_2d 2D quadrature weights
#' @return list of cluster moments and marginal log-likelihood
compute_cluster_moments <- function(k, Y_list, cc_list, X_list, n_k_vec,
                                    B_curr, Sigma_curr, rho_curr,
                                    grid_2d, weights_2d) {
  p <- 2
  Y_k   <- Y_list[[k]]
  X_k   <- X_list[[k]]
  cc_k  <- cc_list[[k]]
  n_k   <- n_k_vec[k]
  dim_k <- p * n_k
  M_nodes <- nrow(grid_2d)

  mean_k_base <- B_curr %*% X_k
  rho_safe <- max(min(rho_curr, 0.999), 1e-5)

  # Prior distribution of center frailty: u ~ N(0, rho * Sigma)
  Sigma_u <- rho_safe * Sigma_curr
  eig_u <- eigen(Sigma_u, symmetric = TRUE)
  eig_u$values <- pmax(eig_u$values, 1e-8)
  L_u <- eig_u$vectors %*% diag(sqrt(2 * eig_u$values), 2, 2) %*%
    t(eig_u$vectors)

  # Conditional error covariance: (1 - rho) * Sigma
  Sigma_e <- (1 - rho_safe) * Sigma_curr
  sig1_sq <- Sigma_e[1, 1]
  sig2_sq <- Sigma_e[2, 2]
  sig12   <- Sigma_e[1, 2]
  r12     <- sig12 / sqrt(sig1_sq * sig2_sq)
  cond_var1 <- sig1_sq * (1 - r12^2)
  cond_var2 <- sig2_sq * (1 - r12^2)
  cond_sd1  <- sqrt(cond_var1)
  cond_sd2  <- sqrt(cond_var2)

  log_L_k   <- numeric(M_nodes)
  node_e_km <- vector("list", M_nodes)
  node_V_k  <- vector("list", M_nodes)

  for (m in 1:M_nodes) {
    u_m <- as.vector(L_u %*% grid_2d[m, ])
    log_lik_m <- 0
    e_km <- numeric(dim_k)
    V_km_diag <- matrix(0, nrow = dim_k, ncol = dim_k)

    for (s in 1:n_k) {
      mu_s  <- mean_k_base[, s] + u_m
      c_s   <- cc_k[, s]
      v_s   <- Y_k[, s]
      idx_s <- c(2 * s - 1, 2 * s)

      if (c_s[1] == 0 && c_s[2] == 0) {
        # Both observed
        e_s <- v_s
        V_s <- matrix(0, 2, 2)
        log_lik_m <- log_lik_m + log_biv_norm(v_s, mu_s, Sigma_e)
      } else if (c_s[1] == 1 && c_s[2] == 0) {
        # Endpoint 1 censored, Endpoint 2 observed
        cond_mu1 <- mu_s[1] + (sig12 / sig2_sq) * (v_s[2] - mu_s[2])
        m1 <- trunc_mom_1d(cond_mu1, cond_var1, v_s[1], Inf)
        e_s <- c(m1[1], v_s[2])
        V_s <- matrix(c(m1[2], 0, 0, 0), 2, 2)
        log_lik_m <- log_lik_m +
          stats::dnorm(v_s[2], mu_s[2], sqrt(sig2_sq), log = TRUE) +
          stats::pnorm((v_s[1] - cond_mu1) / cond_sd1,
                       lower.tail = FALSE, log.p = TRUE)
      } else if (c_s[1] == 0 && c_s[2] == 1) {
        # Endpoint 1 observed, Endpoint 2 censored
        cond_mu2 <- mu_s[2] + (sig12 / sig1_sq) * (v_s[1] - mu_s[1])
        m2 <- trunc_mom_1d(cond_mu2, cond_var2, v_s[2], Inf)
        e_s <- c(v_s[1], m2[1])
        V_s <- matrix(c(0, 0, 0, m2[2]), 2, 2)
        log_lik_m <- log_lik_m +
          stats::dnorm(v_s[1], mu_s[1], sqrt(sig1_sq), log = TRUE) +
          stats::pnorm((v_s[2] - cond_mu2) / cond_sd2,
                       lower.tail = FALSE, log.p = TRUE)
      } else {
        # Both censored: exact 2D MomTrunc moments
        res2d <- MomTrunc::meanvarTMD(lower = v_s, upper = c(Inf, Inf),
                                      mu = mu_s, Sigma = Sigma_e,
                                      dist = "normal")
        e_s <- as.vector(res2d$mean)
        V_s <- res2d$varcov
        tail_p <- as.numeric(mvtnorm::pmvnorm(lower = v_s,
                                              upper = c(Inf, Inf),
                                              mean = mu_s,
                                              sigma = Sigma_e)[1])
        log_lik_m <- log_lik_m + log(max(tail_p, 1e-300))
      }

      e_km[idx_s] <- e_s
      if (sum(c_s) > 0) {
        V_km_diag[idx_s, idx_s] <- V_s
      }
    }

    log_L_k[m]     <- log_lik_m
    node_e_km[[m]] <- e_km
    node_V_k[[m]]  <- V_km_diag
  }

  alpha_k <- log(weights_2d) + log_L_k
  max_alpha <- max(alpha_k)
  sum_exp_alpha <- sum(exp(alpha_k - max_alpha))
  loglik_k <- max_alpha + log(sum_exp_alpha)
  w_star_k <- exp(alpha_k - max_alpha) / sum_exp_alpha

  Omega_exact <- matrix(0, nrow = dim_k, ncol = dim_k)
  y_hat_exact <- numeric(dim_k)

  for (m in 1:M_nodes) {
    w_m <- w_star_k[m]
    if (w_m > 1e-15) {
      Omega_exact <- Omega_exact +
        w_m * (node_V_k[[m]] + outer(node_e_km[[m]], node_e_km[[m]]))
      y_hat_exact <- y_hat_exact + w_m * node_e_km[[m]]
    }
  }

  T_mat_exact <- matrix(y_hat_exact, nrow = p, ncol = n_k)
  mu_k_vec <- as.vector(mean_k_base)
  Delta_exact <- Omega_exact - outer(y_hat_exact, mu_k_vec) -
    outer(mu_k_vec, y_hat_exact) + outer(mu_k_vec, mu_k_vec)
  Delta_exact <- 0.5 * (Delta_exact + t(Delta_exact))

  eig_D <- eigen(Delta_exact, symmetric = TRUE)
  eig_D$values <- pmax(eig_D$values, 1e-6)
  Delta_pd <- eig_D$vectors %*% diag(eig_D$values) %*% t(eig_D$vectors)

  L_k <- t(chol(Delta_pd))
  W1_k <- matrix(0, p, p)
  W2_k <- matrix(0, p, p)

  for (j in 1:dim_k) {
    A_kj <- matrix(L_k[, j], nrow = p, ncol = n_k)
    W1_k <- W1_k + A_kj %*% t(A_kj)
    r_sums <- rowSums(A_kj)
    W2_k <- W2_k + outer(r_sums, r_sums)
  }

  a_k <- 1 / (1 - rho_safe)
  b_k <- -rho_safe / ((1 - rho_safe) * (1 + (n_k - 1) * rho_safe))
  V_sum_k_curr <- a_k * W1_k + b_k * W2_k

  list(
    T_mat = T_mat_exact,
    W1_k = W1_k,
    W2_k = W2_k,
    V_sum_k = V_sum_k_curr,
    loglik_k = loglik_k,
    w_star = w_star_k
  )
}

#' Fit Clustered Matrix-Variate Log-Normal Censored Model
#'
#' Estimates the parameters (B, Sigma, rho) of a clustered matrix-variate
#' log-normal model under right censoring using the Exact ECM algorithm.
#'
#' @param Y list of length K with p x n_k observed log-survival response
#'   matrices
#' @param cc list of length K with p x n_k censoring indicator matrices
#'   (1 = censored, 0 = observed)
#' @param X list of length K with r x n_k covariate design matrices
#' @param Q_pts integer, number of Gauss-Hermite quadrature points per dimension
#'   (default: 5)
#' @param max_iter integer, maximum number of ECM iterations (default: 100)
#' @param tol numeric, Chebyshev convergence tolerance (default: 1e-4)
#' @param n_cores integer, number of CPU cores for parallel evaluation
#'   (default: 1)
#' @param verbose logical, print progress during model fitting (default: TRUE)
#'
#' @return An object of class \code{"mvlnc"} containing:
#'   \item{B}{Estimated p x r regression coefficient matrix}
#'   \item{Sigma}{Estimated p x p residual covariance matrix}
#'   \item{rho}{Estimated intra-cluster correlation scalar}
#'   \item{loglik}{Final observed-data marginal log-likelihood}
#'   \item{iterations}{Total iterations until convergence}
#'   \item{converged}{Logical indicating whether convergence criterion was met}
#'   \item{history}{Data frame of convergence metrics across iterations}
#'   \item{call}{The matched call}
#' @export
fit_mvlnc <- function(Y, cc, X,
                      Q_pts = 5,
                      max_iter = 100,
                      tol = 1e-4,
                      n_cores = 1,
                      verbose = TRUE) {
  call <- match.call()

  # Input validation
  K <- length(Y)
  if (length(cc) != K || length(X) != K) {
    stop("Y, cc, and X must have identical lengths (number of clusters K).")
  }
  p <- nrow(Y[[1]])
  r <- nrow(X[[1]])
  n_k_vec <- vapply(Y, ncol, integer(1))
  N_total <- sum(n_k_vec)
  n_max <- max(n_k_vec)
  min_rho_bound <- -1 / (n_max - 1) + 1e-5
  max_rho_bound <- 0.999

  if (p != 2) {
    stop("Current implementation supports p = 2 endpoints.")
  }

  # Configure 2D Gauss-Hermite Quadrature Grid
  gh <- fastGHQuad::gaussHermiteData(Q_pts)
  grid_1d <- gh$x
  weights_1d <- gh$w / sqrt(pi)
  grid_2d <- as.matrix(expand.grid(grid_1d, grid_1d))
  weights_2d <- as.vector(outer(weights_1d, weights_1d))

  # Initialization via mean-imputed OLS
  all_obs <- unlist(lapply(1:K, function(k) Y[[k]][cc[[k]] == 0]))
  global_mean <- mean(all_obs)
  sum_num_init <- matrix(0, p, r)
  sum_den_init <- matrix(0, r, r)

  for (k in 1:K) {
    d2 <- Y[[k]]
    c2 <- cc[[k]]
    obs_k <- d2[c2 == 0]
    d2[c2 == 1] <- if (length(obs_k) > 0) mean(obs_k) else global_mean
    sum_num_init <- sum_num_init + d2 %*% t(X[[k]])
    sum_den_init <- sum_den_init + X[[k]] %*% t(X[[k]])
  }

  B_curr <- sum_num_init %*% solve(sum_den_init + diag(1e-6, r))
  Sigma_curr <- diag(1, p)
  rho_curr <- 0.05

  # Parallel cluster setup if requested
  use_parallel <- (n_cores > 1) &&
    (.Platform$OS.type != "windows" || n_cores > 1)
  cl <- NULL
  if (use_parallel) {
    cl <- parallel::makeCluster(min(n_cores, K))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, {
      library(Matrix)
      library(fastGHQuad)
      library(MomTrunc)
      library(mvtnorm)
    })
    parallel::clusterExport(cl, varlist = c(
      "Y", "cc", "X", "n_k_vec", "grid_2d", "weights_2d",
      "dnorm_safe", "pnorm_safe", "trunc_mom_1d",
      "log_biv_norm", "compute_cluster_moments"
    ), envir = environment())
  }

  if (verbose) {
    cat("==================================================================\n")
    cat("Fitting Clustered MVLNC Model via Exact ECM\n")
    cat(sprintf("Clusters: K = %d | Total N = %d | Endpoints: p = %d\n",
                K, N_total, p))
    cat(sprintf("Quadrature Grid: Q = %d (%d nodes per cluster)\n",
                Q_pts, Q_pts^2))
    cat(sprintf("Parallel Workers: %d\n", if (use_parallel) n_cores else 1))
    cat("==================================================================\n")
  }

  history_list <- list()
  prev_loglik <- -Inf
  converged <- FALSE

  for (iter in 1:max_iter) {
    iter_start <- Sys.time()

    # E-Step: Evaluate cluster expectations
    if (use_parallel) {
      parallel::clusterExport(
        cl, varlist = c("B_curr", "Sigma_curr", "rho_curr"),
        envir = environment()
      )
      cluster_results <- parallel::parLapplyLB(cl, 1:K, function(k) {
        compute_cluster_moments(k, Y, cc, X, n_k_vec,
                                B_curr, Sigma_curr, rho_curr,
                                grid_2d, weights_2d)
      })
    } else {
      cluster_results <- lapply(1:K, function(k) {
        compute_cluster_moments(k, Y, cc, X, n_k_vec,
                                B_curr, Sigma_curr, rho_curr,
                                grid_2d, weights_2d)
      })
    }

    total_loglik <- sum(vapply(
      cluster_results, function(x) x$loglik_k, numeric(1)
    ))
    diff_loglik <- if (iter > 1) total_loglik - prev_loglik else NA
    prev_loglik <- total_loglik

    # CM-Step 1: Update Regression Coefficients B
    num_B <- matrix(0, p, r)
    den_B <- matrix(0, r, r)
    for (k in 1:K) {
      T_k <- cluster_results[[k]]$T_mat
      X_k <- X[[k]]
      n_k <- n_k_vec[k]
      a_k <- 1 / (1 - rho_curr)
      b_k <- -rho_curr / ((1 - rho_curr) * (1 + (n_k - 1) * rho_curr))
      num_B <- num_B + a_k * (T_k %*% t(X_k)) +
        b_k * outer(rowSums(T_k), rowSums(X_k))
      den_B <- den_B + a_k * (X_k %*% t(X_k)) +
        b_k * outer(rowSums(X_k), rowSums(X_k))
    }
    B_next <- num_B %*% solve(den_B + diag(1e-6, r))

    # CM-Step 2: Update Covariance Matrix Sigma
    V_sum_total <- matrix(0, p, p)
    for (k in 1:K) {
      V_sum_total <- V_sum_total + cluster_results[[k]]$V_sum_k
    }
    Sigma_next <- V_sum_total / N_total
    Sigma_next <- 0.5 * (Sigma_next + t(Sigma_next))
    eig_S <- eigen(Sigma_next, symmetric = TRUE)
    eig_S$values <- pmax(eig_S$values, 1e-6)
    Sigma_next <- eig_S$vectors %*% diag(eig_S$values) %*% t(eig_S$vectors)

    # CM-Step 3: Update Intra-Cluster Correlation rho via 1D Profile Search
    inv_Sigma_next <- solve(Sigma_next)
    profile_q_rho <- function(rho_val) {
      if (rho_val <= min_rho_bound || rho_val >= max_rho_bound) return(-Inf)
      q_val <- 0
      for (k in 1:K) {
        n_k <- n_k_vec[k]
        W1_k <- cluster_results[[k]]$W1_k
        W2_k <- cluster_results[[k]]$W2_k
        logdet_psi_k <- (n_k - 1) * log(1 - rho_val) +
          log(1 + (n_k - 1) * rho_val)
        a_k <- 1 / (1 - rho_val)
        b_k <- -rho_val / ((1 - rho_val) * (1 + (n_k - 1) * rho_val))
        tr_k <- a_k * sum(inv_Sigma_next * W1_k) +
          b_k * sum(inv_Sigma_next * W2_k)
        q_val <- q_val - 0.5 * (p * logdet_psi_k + tr_k)
      }
      q_val
    }

    opt_rho <- stats::optimize(profile_q_rho,
                               interval = c(1e-5, max_rho_bound),
                               maximum = TRUE, tol = 1e-6)
    rho_next <- opt_rho$maximum

    # Convergence check (Chebyshev norm)
    diff_B <- max(abs(B_next - B_curr))
    diff_Sigma <- max(abs(Sigma_next - Sigma_curr))
    diff_rho <- abs(rho_next - rho_curr)
    max_diff <- max(diff_B, diff_Sigma, diff_rho)
    iter_time <- as.numeric(difftime(Sys.time(), iter_start, units = "secs"))

    history_list[[iter]] <- data.frame(
      iter = iter,
      loglik = total_loglik,
      max_diff = max_diff,
      diff_B = diff_B,
      diff_Sigma = diff_Sigma,
      diff_rho = diff_rho,
      rho = rho_next,
      iter_time = iter_time
    )

    if (verbose) {
      cat(sprintf(
        "Iter %3d | Diff: %.5f | LogLik: %9.2f | Rho: %.5f | Time: %4.1fs\n",
        iter, max_diff, total_loglik, rho_next, iter_time
      ))
    }

    B_curr <- B_next
    Sigma_curr <- Sigma_next
    rho_curr <- rho_next

    if (max_diff < tol) {
      converged <- TRUE
      if (verbose) cat(sprintf("Converged in %d iterations!\n", iter))
      break
    }
  }

  history_df <- do.call(rbind, history_list)

  structure(
    list(
      B = B_curr,
      Sigma = Sigma_curr,
      rho = rho_curr,
      loglik = total_loglik,
      iterations = iter,
      converged = converged,
      history = history_df,
      cluster_results = cluster_results,
      Q_pts = Q_pts,
      call = call
    ),
    class = "mvlnc"
  )
}
