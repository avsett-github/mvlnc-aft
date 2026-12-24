# S3 methods and natural-scale dependence helpers for MVLNC fits.

#' Print Method for MVLNC Model Fits
#'
#' @param x object of class \code{"mvlnc"}
#' @param digits integer significant digits (default: 4)
#' @param ... additional arguments passed to print
print.mvlnc <- function(x, digits = 4, ...) {
  cat("\nClustered Matrix-Variate Log-Normal Censored Model Fit\n")
  cat("------------------------------------------------------\n")
  cat(sprintf("Iterations:                %d (%s)\n",
              x$iterations,
              if (x$converged) "Converged" else "Max iterations reached"))
  cat(sprintf("Marginal Log-Likelihood:   %.2f\n", x$loglik))
  cat(sprintf("Intra-Cluster Corr (rho):  %.*f\n\n", digits, x$rho))

  cat("Estimated Regression Matrix B (p x r):\n")
  print(round(x$B, digits))

  cat("\nEstimated Residual Covariance Sigma (p x p):\n")
  print(round(x$Sigma, digits))

  nat_corr <- natural_scale_correlation(x$Sigma, x$rho)
  cat(sprintf("\nLatent Cross-Endpoint Correlation r_12: %.*f\n",
              digits, nat_corr$r_latent))
  cat(sprintf("Natural-Scale Cross-Endpoint Corr:      %.*f\n",
              digits, nat_corr$r_natural))
  cat(sprintf("Natural-Scale Intra-Center Corr (j=1):  %.*f\n",
              digits, nat_corr$icc_natural[1]))
  cat(sprintf("Natural-Scale Intra-Center Corr (j=2):  %.*f\n\n",
              digits, nat_corr$icc_natural[2]))
  invisible(x)
}

#' Extract Regression Coefficients
#'
#' @param object object of class \code{"mvlnc"}
#' @param ... unused
coef.mvlnc <- function(object, ...) {
  object$B
}

#' Extract Residual Covariance Matrix
#'
#' @param object object of class \code{"mvlnc"}
#' @param ... unused
vcov.mvlnc <- function(object, ...) {
  object$Sigma
}

#' Summary Method for MVLNC Model Fits
#'
#' @param object object of class \code{"mvlnc"}
#' @param ... unused
summary.mvlnc <- function(object, ...) {
  p <- nrow(object$B)
  r <- ncol(object$B)

  ep_names <- c("Endpoint 1 (Allograft)", "Endpoint 2 (Mortality)")
  if (p > 2) ep_names <- paste("Endpoint", seq_len(p))

  cat("\n------------------------------------------------------\n")
  cat("MVLNC Model Parameter Summary\n")
  cat("------------------------------------------------------\n")

  for (j in seq_len(p)) {
    cat(sprintf("\n--- %s ---\n", ep_names[j]))
    b_j <- object$B[j, ]
    df_j <- data.frame(
      Estimate = round(b_j, 4),
      Time_Ratio = round(exp(b_j), 4)
    )
    rownames(df_j) <- if (!is.null(colnames(object$B))) {
      colnames(object$B)
    } else {
      paste0("X", seq_len(r))
    }
    print(df_j)
  }

  nat <- natural_scale_correlation(object$Sigma, object$rho)
  cat("\n--- Dependence Structure ---\n")
  cat(sprintf("Intra-Cluster Correlation (rho):    %.4f\n", object$rho))
  cat(sprintf("Latent Correlation (r_12):          %.4f\n", nat$r_latent))
  cat(sprintf("Natural Same-Subject Corr (Scen A): %.4f\n", nat$r_natural))
  cat(sprintf("Natural Intra-Center Corr (Scen C): (%.4f, %.4f)\n\n",
              nat$icc_natural[1], nat$icc_natural[2]))
  invisible(object)
}

#' Natural-Scale Correlation Conversions for Clustered MVLN Models
#'
#' Evaluates log-scale and natural-scale Pearson correlations for the
#' within-subject (Scenario A) and intra-cluster (Scenario C) regimes.
#'
#' @param Sigma 2x2 log-scale covariance matrix
#' @param rho optional scalar intra-cluster correlation (default: 0)
#' @return List with r_latent, r_natural, icc_natural, and cross_icc_natural
natural_scale_correlation <- function(Sigma, rho = 0) {
  if (nrow(Sigma) != 2 || ncol(Sigma) != 2) {
    stop("Sigma must be a 2x2 matrix.")
  }

  sig11 <- Sigma[1, 1]
  sig22 <- Sigma[2, 2]
  sig12 <- Sigma[1, 2]

  r_latent <- sig12 / sqrt(sig11 * sig22)
  d1 <- exp(sig11) - 1
  d2 <- exp(sig22) - 1

  # Scenario A: same subject across endpoints
  r_natural <- (exp(sig12) - 1) / sqrt(d1 * d2)

  # Scenario C: distinct subjects within the same center
  icc1 <- (exp(rho * sig11) - 1) / d1
  icc2 <- (exp(rho * sig22) - 1) / d2
  cross_icc <- (exp(rho * sig12) - 1) / sqrt(d1 * d2)

  list(
    r_latent = r_latent,
    r_natural = r_natural,
    icc_natural = c(icc1, icc2),
    cross_icc_natural = cross_icc
  )
}
