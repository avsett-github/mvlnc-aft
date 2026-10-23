# ==============================================================================
# Marginal Randomized-Normal Residual Diagnostics for MVLNC Models
# Author: Aditya V. Sett
# Description: Implements randomized quantile residuals for right-censored
#              matrix-variate log-normal models following Equation (16)
#              and Web Appendix F of the Biometrics manuscript.
# ==============================================================================

#' Compute Marginal Randomized-Normal Residuals for MVLNC Models
#'
#' Evaluates randomized-normal quantile residuals for right-censored survival
#' data under the clustered matrix-variate log-normal model.
#'
#' @param fit an object of class \code{"mvlnc"} or list with components
#'   B and Sigma
#' @param Y list of response matrices (p x n_k). If NULL, uses data from fit
#' @param cc list of censoring indicator matrices (p x n_k)
#' @param X list of covariate design matrices (r x n_k)
#' @param n_draws integer, number of independent uniform randomizations for
#'   censored endpoints (default: 20)
#' @param n_points integer, number of quantile evaluation coordinates
#'   (default: 199)
#' @param seed integer, optional random seed for reproducibility (default: 42)
#'
#' @return A list containing:
#'   \item{residuals}{List of length p with matrices (N x n_draws) of residuals}
#'   \item{qq_data}{Data frame of quantile coordinates
#'     (endpoint, draw, probability, x, y)}
#'   \item{standardized_thresholds}{List of length p with raw a_{k,j,s}}
#'   \item{censoring}{List of length p with binary censoring indicators}
#' @export
residuals_mvlnc <- function(fit,
                            Y = NULL,
                            cc = NULL,
                            X = NULL,
                            n_draws = 20,
                            n_points = 199,
                            seed = 42) {
  if (!is.null(seed)) set.seed(seed)

  B <- fit$B
  Sigma <- fit$Sigma
  p <- nrow(B)

  K <- length(Y)
  if (length(cc) != K || length(X) != K) {
    stop("Y, cc, and X must have identical lengths.")
  }

  endpoints <- c("Allograft failure", "Patient mortality")
  if (p > 2) {
    endpoints <- paste("Endpoint", 1:p)
  }

  res_list <- vector("list", p)
  thresh_list <- vector("list", p)
  cens_list <- vector("list", p)
  qq_rows <- list()

  probs <- seq(0.005, 0.995, length.out = n_points)
  ref_quantiles <- stats::qnorm(probs)

  for (j in 1:p) {
    sig_jj <- sqrt(Sigma[j, j])
    b_j <- B[j, ]

    a_vec <- numeric(0)
    delta_vec <- integer(0)

    for (k in 1:K) {
      Y_k <- Y[[k]][j, ]
      X_k <- X[[k]]
      c_k <- cc[[k]][j, ]

      mu_kj <- as.vector(b_j %*% X_k)
      a_kj <- (Y_k - mu_kj) / sig_jj

      a_vec <- c(a_vec, a_kj)
      delta_vec <- c(delta_vec, c_k)
    }

    N_total <- length(a_vec)
    res_mat <- matrix(0, nrow = N_total, ncol = n_draws)

    # Observed events: deterministic standardized residual
    obs_idx <- which(delta_vec == 0)
    cens_idx <- which(delta_vec == 1)

    for (draw in 1:n_draws) {
      r_draw <- numeric(N_total)
      r_draw[obs_idx] <- a_vec[obs_idx]

      if (length(cens_idx) > 0) {
        A_draw <- stats::runif(length(cens_idx))
        surv_a <- stats::pnorm(a_vec[cens_idx], lower.tail = FALSE)
        surv_a <- pmax(surv_a, 1e-15)
        # Randomized draw from truncated standard normal above a
        r_draw[cens_idx] <- stats::qnorm(A_draw * surv_a, lower.tail = FALSE)
      }

      res_mat[, draw] <- r_draw

      emp_quantiles <- stats::quantile(r_draw, probs = probs, names = FALSE)

      qq_rows[[length(qq_rows) + 1L]] <- data.frame(
        endpoint = endpoints[j],
        draw = draw,
        probability = probs,
        x = ref_quantiles,
        y = emp_quantiles,
        stringsAsFactors = FALSE
      )
    }

    res_list[[j]] <- res_mat
    thresh_list[[j]] <- a_vec
    cens_list[[j]] <- delta_vec
  }

  names(res_list) <- endpoints[1:p]
  names(thresh_list) <- endpoints[1:p]
  names(cens_list) <- endpoints[1:p]

  qq_df <- do.call(rbind, qq_rows)

  structure(
    list(
      residuals = res_list,
      qq_data = qq_df,
      standardized_thresholds = thresh_list,
      censoring = cens_list,
      endpoints = endpoints[1:p],
      n_draws = n_draws,
      n_points = n_points
    ),
    class = "mvlnc_residuals"
  )
}

#' Plot Marginal Randomized-Normal Residual Q-Q Diagnostics
#'
#' Generates publication-quality side-by-side Q-Q plots comparing randomized
#' residuals to the standard normal reference distribution.
#'
#' @param x an object of class \code{"mvlnc_residuals"}
#' @param ... additional arguments passed to plot methods
#'
#' @return A ggplot2 / patchwork object
#' @export
plot.mvlnc_residuals <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      !requireNamespace("patchwork", quietly = TRUE)) {
    stop("Packages 'ggplot2' and 'patchwork' are required for plotting.")
  }

  qq <- x$qq_data
  endpoints <- unique(qq$endpoint)

  pub_theme <- ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold", size = 12, hjust = 0.5,
        margin = ggplot2::margin(b = 6)
      ),
      axis.title = ggplot2::element_text(face = "bold", size = 10),
      axis.text = ggplot2::element_text(color = "black", size = 9),
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        color = "grey92", linewidth = 0.4
      )
    )

  keys <- c("Randomized residual quantiles", "Standard normal reference")
  limits <- range(c(qq$x, qq$y)) + c(-0.15, 0.15)
  reference <- data.frame(x = limits, y = limits)

  panels <- list()
  labels <- c("(a) Allograft Failure", "(b) Patient Mortality")

  for (i in seq_along(endpoints)) {
    ep <- endpoints[i]
    d <- qq[qq$endpoint == ep, ]
    title_lab <- if (i <= length(labels)) labels[i] else ep

    p <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_line(
        ggplot2::aes(
          group = draw,
          colour = "Randomized residual quantiles",
          linetype = "Randomized residual quantiles"
        ),
        alpha = 0.25, linewidth = 0.55
      ) +
      ggplot2::geom_line(
        data = reference,
        ggplot2::aes(
          x = x, y = y,
          colour = "Standard normal reference",
          linetype = "Standard normal reference"
        ),
        inherit.aes = FALSE, linewidth = 0.9
      ) +
      ggplot2::scale_colour_manual(
        values = stats::setNames(c("#2b5c8f", "#e69f00"), keys),
        breaks = keys
      ) +
      ggplot2::scale_linetype_manual(
        values = stats::setNames(c("solid", "dotdash"), keys),
        breaks = keys
      ) +
      ggplot2::coord_fixed(ratio = 1, xlim = limits, ylim = limits) +
      ggplot2::labs(
        title = title_lab,
        x = "Standard normal quantile",
        y = "Residual quantile"
      ) +
      pub_theme

    panels[[i]] <- p
  }

  if (length(panels) == 2) {
    fig <- (panels[[1]] | panels[[2]]) +
      patchwork::plot_layout(guides = "collect") &
      ggplot2::theme(legend.position = "bottom")
  } else {
    fig <- panels[[1]]
  }

  fig
}
