# Core estimation routines for clustered MVLNC regression models.

# Safeguarded univariate normal density
dnorm_safe <- function(x) {
  pmax(stats::dnorm(x), 1e-300)
}

# Safeguarded univariate normal CDF
pnorm_safe <- function(x) {
  pmin(pmax(stats::pnorm(x), 1e-300), 1 - 1e-16)
}

# First and second moments of univariate normal truncated to [lower, upper]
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

# Bivariate normal log-density
log_biv_norm <- function(x, mu, Sigma) {
  diff <- x - mu
  det_s <- Sigma[1, 1] * Sigma[2, 2] - Sigma[1, 2]^2
  if (det_s <= 1e-12) return(-1e10)
  inv_s <- matrix(
    c(Sigma[2, 2], -Sigma[1, 2], -Sigma[1, 2], Sigma[1, 1]),
    nrow = 2, ncol = 2
  ) / det_s
  quad <- sum(diff * (inv_s %*% diff))
  -log(2 * pi) - 0.5 * log(det_s) - 0.5 * quad
}

# Default worker count: physical cores minus one (adjust as needed)
default_n_cores <- function() {
  n_phys <- suppressWarnings(parallel::detectCores(logical = FALSE))
  if (is.na(n_phys) || n_phys < 2L) return(1L)
  as.integer(n_phys - 1L)
}

# Construct 2D Gauss-Hermite quadrature nodes and normalized weights
build_gh_grid <- function(Q_pts) {
  gh <- fastGHQuad::gaussHermiteData(Q_pts)
  w1 <- gh$w / sqrt(pi)
  list(
    grid_2d = as.matrix(expand.grid(gh$x, gh$x)),
    weights_2d = as.vector(outer(w1, w1))
  )
}

# Cluster-level E-step moments and marginal log-likelihood via 2D quadrature
compute_cluster_moments <- function(k, Y_list, cc_list, X_list, n_k_vec,
                                    B_curr, Sigma_curr, rho_curr,
                                    grid_2d, weights_2d,
                                    moments = TRUE) {
  p <- 2L
  Y_k <- Y_list[[k]]
  X_k <- X_list[[k]]
  cc_k <- cc_list[[k]]
  n_k <- n_k_vec[k]
  dim_k <- p * n_k
  M_nodes <- nrow(grid_2d)

  mean_k_base <- B_curr %*% X_k
  rho_safe <- max(min(rho_curr, 0.999), 1e-5)

  # Center random effect transformation: u = L_u %*% z, z ~ N(0, I/2)
  Sigma_u <- rho_safe * Sigma_curr
  eig_u <- eigen(Sigma_u, symmetric = TRUE)
  eig_u$values <- pmax(eig_u$values, 1e-8)
  L_u <- eig_u$vectors %*% diag(sqrt(2 * eig_u$values), 2, 2) %*%
    t(eig_u$vectors)

  # Subject-level error covariance conditional on center effect
  Sigma_e <- (1 - rho_safe) * Sigma_curr
  sig1_sq <- Sigma_e[1, 1]
  sig2_sq <- Sigma_e[2, 2]
  sig12 <- Sigma_e[1, 2]
  r12 <- sig12 / sqrt(sig1_sq * sig2_sq)
  cond_var1 <- sig1_sq * (1 - r12^2)
  cond_var2 <- sig2_sq * (1 - r12^2)
  cond_sd1 <- sqrt(cond_var1)
  cond_sd2 <- sqrt(cond_var2)

  log_L_k <- numeric(M_nodes)
  if (moments) {
    node_e_km <- vector("list", M_nodes)
    node_V_k <- vector("list", M_nodes)
  }

  for (m in seq_len(M_nodes)) {
    u_m <- as.vector(L_u %*% grid_2d[m, ])
    log_lik_m <- 0
    if (moments) {
      e_km <- numeric(dim_k)
      V_km_diag <- matrix(0, nrow = dim_k, ncol = dim_k)
    }

    for (s in seq_len(n_k)) {
      mu_s <- mean_k_base[, s] + u_m
      c_s <- cc_k[, s]
      v_s <- Y_k[, s]
      idx_s <- c(2L * s - 1L, 2L * s)

      if (c_s[1] == 0 && c_s[2] == 0) {
        log_lik_m <- log_lik_m + log_biv_norm(v_s, mu_s, Sigma_e)
        if (moments) {
          e_s <- v_s
          V_s <- matrix(0, 2, 2)
        }
      } else if (c_s[1] == 1 && c_s[2] == 0) {
        cond_mu1 <- mu_s[1] + (sig12 / sig2_sq) * (v_s[2] - mu_s[2])
        log_lik_m <- log_lik_m +
          stats::dnorm(v_s[2], mu_s[2], sqrt(sig2_sq), log = TRUE) +
          stats::pnorm((v_s[1] - cond_mu1) / cond_sd1,
                       lower.tail = FALSE, log.p = TRUE)
        if (moments) {
          m1 <- trunc_mom_1d(cond_mu1, cond_var1, v_s[1], Inf)
          e_s <- c(m1[1], v_s[2])
          V_s <- matrix(c(m1[2], 0, 0, 0), 2, 2)
        }
      } else if (c_s[1] == 0 && c_s[2] == 1) {
        cond_mu2 <- mu_s[2] + (sig12 / sig1_sq) * (v_s[1] - mu_s[1])
        log_lik_m <- log_lik_m +
          stats::dnorm(v_s[1], mu_s[1], sqrt(sig1_sq), log = TRUE) +
          stats::pnorm((v_s[2] - cond_mu2) / cond_sd2,
                       lower.tail = FALSE, log.p = TRUE)
        if (moments) {
          m2 <- trunc_mom_1d(cond_mu2, cond_var2, v_s[2], Inf)
          e_s <- c(v_s[1], m2[1])
          V_s <- matrix(c(0, 0, 0, m2[2]), 2, 2)
        }
      } else {
        tail_p <- as.numeric(mvtnorm::pmvnorm(
          lower = v_s, upper = c(Inf, Inf),
          mean = mu_s, sigma = Sigma_e
        )[1])
        log_lik_m <- log_lik_m + log(max(tail_p, 1e-300))
        if (moments) {
          res2d <- MomTrunc::meanvarTMD(
            lower = v_s, upper = c(Inf, Inf),
            mu = mu_s, Sigma = Sigma_e, dist = "normal"
          )
          e_s <- as.vector(res2d$mean)
          V_s <- res2d$varcov
        }
      }

      if (moments) {
        e_km[idx_s] <- e_s
        if (sum(c_s) > 0) V_km_diag[idx_s, idx_s] <- V_s
      }
    }

    log_L_k[m] <- log_lik_m
    if (moments) {
      node_e_km[[m]] <- e_km
      node_V_k[[m]] <- V_km_diag
    }
  }

  alpha_k <- log(weights_2d) + log_L_k
  max_alpha <- max(alpha_k)
  sum_exp <- sum(exp(alpha_k - max_alpha))
  loglik_k <- max_alpha + log(sum_exp)
  w_star_k <- exp(alpha_k - max_alpha) / sum_exp
  nodes_u <- t(L_u %*% t(grid_2d))

  if (!moments) {
    return(list(w_star = w_star_k, nodes = nodes_u, loglik_k = loglik_k))
  }

  Omega_k <- matrix(0, nrow = dim_k, ncol = dim_k)
  y_hat_k <- numeric(dim_k)
  for (m in seq_len(M_nodes)) {
    w_m <- w_star_k[m]
    if (w_m > 1e-15) {
      Omega_k <- Omega_k +
        w_m * (node_V_k[[m]] + outer(node_e_km[[m]], node_e_km[[m]]))
      y_hat_k <- y_hat_k + w_m * node_e_km[[m]]
    }
  }

  T_mat_k <- matrix(y_hat_k, nrow = p, ncol = n_k)
  mu_k_vec <- as.vector(mean_k_base)
  Delta_k <- Omega_k - outer(y_hat_k, mu_k_vec) -
    outer(mu_k_vec, y_hat_k) + outer(mu_k_vec, mu_k_vec)
  Delta_k <- 0.5 * (Delta_k + t(Delta_k))

  eig_D <- eigen(Delta_k, symmetric = TRUE)
  eig_D$values <- pmax(eig_D$values, 1e-6)
  Delta_pd <- eig_D$vectors %*% diag(eig_D$values) %*% t(eig_D$vectors)

  L_k <- t(chol(Delta_pd))
  W1_k <- matrix(0, p, p)
  W2_k <- matrix(0, p, p)

  for (j in seq_len(dim_k)) {
    A_kj <- matrix(L_k[, j], nrow = p, ncol = n_k)
    W1_k <- W1_k + A_kj %*% t(A_kj)
    r_sums <- rowSums(A_kj)
    W2_k <- W2_k + outer(r_sums, r_sums)
  }

  a_k <- 1 / (1 - rho_safe)
  b_k <- -rho_safe / ((1 - rho_safe) * (1 + (n_k - 1) * rho_safe))
  V_sum_k <- a_k * W1_k + b_k * W2_k

  list(
    T_mat = T_mat_k,
    W1_k = W1_k,
    W2_k = W2_k,
    V_sum_k = V_sum_k,
    loglik_k = loglik_k,
    w_star = w_star_k,
    nodes = nodes_u
  )
}

#' Fit Clustered Matrix-Variate Log-Normal Censored Model
#'
#' Estimates (B, Sigma, rho) for clustered survival matrices with right
#' censoring using an ECM algorithm with 2D Gauss-Hermite quadrature.
#'
#' @param Y list of K response matrices (p x n_k) on the log-survival scale
#' @param cc list of K censoring indicator matrices (1 = censored, 0 = observed)
#' @param X list of K covariate design matrices (r x n_k)
#' @param Q_pts integer quadrature points per axis (default: 9)
#' @param max_iter integer maximum ECM iterations (default: 200)
#' @param tol numeric stopping tolerance on Chebyshev parameter change
#'   (default: 1e-4)
#' @param n_cores integer worker cores (default: physical cores minus 1;
#'   adjust as needed)
#' @param init optional list(B, Sigma, rho) for warm starts
#' @param verbose logical print iteration progress (default: TRUE)
#' @return An object of class \code{"mvlnc"}
fit_mvlnc <- function(Y, cc, X,
                      Q_pts = 9,
                      max_iter = 200,
                      tol = 1e-4,
                      n_cores = default_n_cores(),
                      init = NULL,
                      verbose = TRUE) {
  call <- match.call()

  K <- length(Y)
  if (length(cc) != K || length(X) != K) {
    stop("Y, cc, and X must have identical lengths (K).")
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

  gh_grid <- build_gh_grid(Q_pts)
  grid_2d <- gh_grid$grid_2d
  weights_2d <- gh_grid$weights_2d

  if (!is.null(init)) {
    B_curr <- init$B
    Sigma_curr <- init$Sigma
    rho_curr <- init$rho
  } else {
    all_obs <- unlist(lapply(seq_len(K), function(k) Y[[k]][cc[[k]] == 0]))
    global_mean <- mean(all_obs)
    sum_num_init <- matrix(0, p, r)
    sum_den_init <- matrix(0, r, r)

    for (k in seq_len(K)) {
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
  }

  # Adjust core count as needed
  n_workers <- max(1L, min(as.integer(n_cores), K))
  if (is.na(n_workers)) n_workers <- 1L
  use_parallel <- n_workers > 1L

  cl <- NULL
  if (use_parallel) {
    cl <- parallel::makeCluster(n_workers)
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
    cat("------------------------------------------------------------------\n")
    cat("Fitting Clustered MVLNC Model via ECM\n")
    cat(sprintf("Clusters: K = %d | Total N = %d | Endpoints: p = %d\n",
                K, N_total, p))
    cat(sprintf("Quadrature: Q = %d (%d nodes per cluster)\n",
                Q_pts, Q_pts^2))
    cat(sprintf("Parallel Workers: %d\n", n_workers))
    cat("------------------------------------------------------------------\n")
  }

  history_list <- vector("list", max_iter)
  converged <- FALSE
  final_iter <- 0L

  for (iter in seq_len(max_iter)) {
    iter_start <- Sys.time()
    final_iter <- iter

    if (use_parallel) {
      parallel::clusterExport(
        cl, varlist = c("B_curr", "Sigma_curr", "rho_curr"),
        envir = environment()
      )
      cluster_results <- parallel::parLapplyLB(cl, seq_len(K), function(k) {
        compute_cluster_moments(k, Y, cc, X, n_k_vec,
                                B_curr, Sigma_curr, rho_curr,
                                grid_2d, weights_2d)
      })
    } else {
      cluster_results <- lapply(seq_len(K), function(k) {
        compute_cluster_moments(k, Y, cc, X, n_k_vec,
                                B_curr, Sigma_curr, rho_curr,
                                grid_2d, weights_2d)
      })
    }

    total_loglik <- sum(vapply(
      cluster_results, function(x) x$loglik_k, numeric(1)
    ))

    # CM-step 1: Regression coefficients B
    num_B <- matrix(0, p, r)
    den_B <- matrix(0, r, r)
    for (k in seq_len(K)) {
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

    # CM-step 2: Cross-endpoint covariance Sigma
    V_sum_total <- matrix(0, p, p)
    for (k in seq_len(K)) {
      V_sum_total <- V_sum_total + cluster_results[[k]]$V_sum_k
    }
    Sigma_next <- V_sum_total / N_total
    Sigma_next <- 0.5 * (Sigma_next + t(Sigma_next))
    eig_S <- eigen(Sigma_next, symmetric = TRUE)
    eig_S$values <- pmax(eig_S$values, 1e-6)
    Sigma_next <- eig_S$vectors %*% diag(eig_S$values) %*% t(eig_S$vectors)

    # CM-step 3: Intra-cluster correlation rho via 1D profile search
    inv_Sigma_next <- solve(Sigma_next)
    profile_q_rho <- function(rho_val) {
      if (rho_val <= min_rho_bound || rho_val >= max_rho_bound) return(-Inf)
      q_val <- 0
      for (k in seq_len(K)) {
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
      if (verbose) cat(sprintf("Converged in %d iterations.\n", iter))
      break
    }
  }

  history_df <- do.call(rbind, history_list[seq_len(final_iter)])

  structure(
    list(
      B = B_curr,
      Sigma = Sigma_curr,
      rho = rho_curr,
      loglik = total_loglik,
      iterations = final_iter,
      converged = converged,
      history = history_df,
      cluster_results = cluster_results,
      Q_pts = Q_pts,
      method = "MVLNC-ECM",
      call = call
    ),
    class = "mvlnc"
  )
}
