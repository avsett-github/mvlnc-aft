# Center-level Mahalanobis Q-Q residual diagnostics for MVLNC models.

draw_one_tail <- function(n, mu, sd, lower) {
  log_tail <- stats::pnorm((lower - mu) / sd,
                           lower.tail = FALSE, log.p = TRUE)
  if (!is.finite(log_tail)) stop("Nonfinite univariate log tail.")
  mu + sd * stats::qnorm(log(stats::runif(n)) + log_tail,
                         lower.tail = FALSE, log.p = TRUE)
}

draw_two_tails <- function(n, mu, S, lower) {
  x <- TruncatedNormal::rtmvnorm(
    n = n, mu = as.vector(mu), sigma = S,
    lb = as.vector(lower), ub = c(Inf, Inf)
  )
  x <- matrix(x, nrow = n, ncol = 2L)
  if (any(!is.finite(x)) || any(sweep(x, 2L, lower, "-") < -1e-9)) {
    stop("Invalid bivariate truncated-normal draw.")
  }
  x
}

complete_cluster_grid <- function(Y, cc, X, fit, post, n_completions) {
  n <- ncol(Y)
  base_mu <- fit$B %*% X
  S <- (1 - fit$rho) * fit$Sigma
  M_nodes <- length(post$weights)
  chosen <- sample.int(M_nodes, n_completions,
                       replace = TRUE, prob = post$weights)
  complete <- array(rep(as.vector(Y), n_completions),
                    dim = c(2L, n, n_completions))

  for (node in unique(chosen)) {
    reps <- which(chosen == node)
    nr <- length(reps)
    mu <- base_mu + post$nodes[node, ]
    for (s in seq_len(n)) {
      missing <- which(cc[, s] == 1L)
      if (!length(missing)) next
      if (length(missing) == 2L) {
        draws <- draw_two_tails(nr, mu[, s], S, Y[, s])
        complete[1L, s, reps] <- draws[, 1L]
        complete[2L, s, reps] <- draws[, 2L]
      } else {
        j <- missing
        t_idx <- 3L - j
        cm <- mu[j, s] + S[j, t_idx] / S[t_idx, t_idx] *
          (Y[t_idx, s] - mu[t_idx, s])
        cv <- S[j, j] - S[j, t_idx]^2 / S[t_idx, t_idx]
        complete[j, s, reps] <- draw_one_tail(nr, cm, sqrt(cv), Y[j, s])
      }
    }
  }

  list(completed = complete, chosen_nodes = chosen)
}

quadratic_distance <- function(R, S, rho) {
  n <- ncol(R)
  scaled <- solve(S, R)
  a <- 1 / (1 - rho)
  b <- -rho / ((1 - rho) * (1 + (n - 1) * rho))
  val <- a * sum(R * scaled) + b * sum(rowSums(R) * rowSums(scaled))
  if (!is.finite(val) || val < 0) stop("Invalid squared Mahalanobis distance.")
  val
}

distance_to_normal <- function(distance, df) {
  stats::qnorm(stats::pchisq(distance, df, lower.tail = FALSE, log.p = TRUE),
               lower.tail = FALSE, log.p = TRUE)
}

#' Compute Joint Center-Level Residual Diagnostics for MVLNC Models
#'
#' Generates conditional completions of right-censored entries across centers,
#' evaluates cluster Mahalanobis quadratic distances via Sherman-Morrison
#' inversion, and transforms chi-square p-values to standard normal scores.
#'
#' @param fit fitted \code{"mvlnc"} object or list with B, Sigma, rho
#' @param Y list of K response matrices (p x n_k)
#' @param cc list of K censoring indicator matrices
#' @param X list of K covariate design matrices
#' @param n_completions integer conditional completions per center
#'   (default: 100)
#' @param Q_pts optional quadrature points per axis (defaults to fit$Q_pts or 9)
#' @param seed optional random seed for reproducibility (default: 20261029)
#' @return Object of class \code{"mvlnc_residuals"}
residuals_mvlnc <- function(fit, Y, cc, X,
                            n_completions = 100L,
                            Q_pts = NULL,
                            seed = 20261029L) {
  if (!requireNamespace("TruncatedNormal", quietly = TRUE)) {
    stop("Package 'TruncatedNormal' is required for residual completions.")
  }
  if (!is.null(seed)) set.seed(seed)

  K <- length(Y)
  if (length(cc) != K || length(X) != K) {
    stop("Y, cc, and X must have identical lengths (K).")
  }
  p <- nrow(fit$B)
  if (is.null(Q_pts)) {
    Q_pts <- if (!is.null(fit$Q_pts)) as.integer(fit$Q_pts) else 9L
  }

  gh_grid <- build_gh_grid(Q_pts)
  n_k_vec <- vapply(Y, ncol, integer(1))

  scores <- matrix(NA_real_, nrow = n_completions, ncol = K)
  distances <- matrix(NA_real_, nrow = n_completions, ncol = K)

  for (k in seq_len(K)) {
    if (!is.null(fit$cluster_results) &&
        !is.null(fit$cluster_results[[k]]$w_star) &&
        !is.null(fit$cluster_results[[k]]$nodes)) {
      post <- list(
        weights = fit$cluster_results[[k]]$w_star,
        nodes = fit$cluster_results[[k]]$nodes
      )
    } else {
      res_k <- compute_cluster_moments(
        k, Y, cc, X, n_k_vec, fit$B, fit$Sigma, fit$rho,
        gh_grid$grid_2d, gh_grid$weights_2d, moments = FALSE
      )
      post <- list(weights = res_k$w_star, nodes = res_k$nodes)
    }

    draw <- complete_cluster_grid(Y[[k]], cc[[k]], X[[k]],
                                  fit, post, n_completions)
    mu <- fit$B %*% X[[k]]
    for (ell in seq_len(n_completions)) {
      distances[ell, k] <- quadratic_distance(
        draw$completed[, , ell] - mu, fit$Sigma, fit$rho
      )
    }
    scores[, k] <- distance_to_normal(distances[, k], p * n_k_vec[k])
  }

  colnames(scores) <- sprintf("C%02d", seq_len(K))
  colnames(distances) <- sprintf("C%02d", seq_len(K))

  structure(
    list(
      scores = scores,
      distances = distances,
      primary_completion = 1L,
      n_completions = n_completions,
      Q_pts = Q_pts
    ),
    class = "mvlnc_residuals"
  )
}

#' Plot Center-Level Mahalanobis Q-Q Diagnostics
#'
#' @param x object of class \code{"mvlnc_residuals"}
#' @param ... additional arguments (unused)
#' @return A ggplot object
plot.mvlnc_residuals <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.")
  }

  scores <- x$scores
  K <- ncol(scores)
  M <- nrow(scores)
  q_ref <- stats::qnorm((seq_len(K) - 0.5) / K)

  curves <- do.call(rbind, lapply(seq_len(M), function(i) {
    data.frame(x = q_ref, y = sort(scores[i, ]), completion = i)
  }))
  primary <- curves[curves$completion == x$primary_completion, ]
  comp_label <- sprintf("%d completions", M)
  labels <- c("First completion", comp_label, "Normal reference")
  colors <- stats::setNames(c("#2b5c8f", "#2b5c8f", "#e69f00"), labels)
  curve_alpha <- if (M >= 50L) 0.085 else min(0.35, 3.0 / M)

  ggplot2::ggplot() +
    ggplot2::geom_abline(
      ggplot2::aes(intercept = 0, slope = 1, colour = labels[3]),
      linewidth = 0.8, linetype = "dotdash"
    ) +
    ggplot2::geom_line(
      data = curves,
      ggplot2::aes(x = x, y = y, group = completion, colour = labels[2]),
      alpha = curve_alpha, linewidth = 0.35
    ) +
    ggplot2::geom_point(
      data = primary,
      ggplot2::aes(x = x, y = y, colour = labels[1]),
      size = 2.6
    ) +
    ggplot2::scale_colour_manual(values = colors, breaks = labels) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      nrow = 1, byrow = TRUE,
      override.aes = list(
        alpha = c(1, 0.35, 1),
        shape = c(16, NA, NA),
        linetype = c("blank", "solid", "dotdash")
      )
    )) +
    ggplot2::labs(
      x = "Standard normal quantile",
      y = "Transformed center distance"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(
        colour = "grey90", linewidth = 0.3
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA),
      axis.title = ggplot2::element_text(size = 11, face = "bold"),
      axis.text = ggplot2::element_text(size = 10, colour = "black"),
      axis.ticks = ggplot2::element_line(colour = "black"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 10),
      legend.key.width = grid::unit(1.3, "lines"),
      plot.margin = ggplot2::margin(8, 10, 5, 8)
    )
}
