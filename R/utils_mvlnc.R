# ==============================================================================
# S3 Methods and Mathematical Utilities for MVLNC Model Objects
# Author: Aditya V. Sett
# Description: Print, summary, extraction methods, and natural-scale correlation
#              conversion for clustered matrix-variate log-normal models.
# ==============================================================================

#' Print Method for MVLNC Model Fits
#'
#' @param x an object of class \code{"mvlnc"}
#' @param digits integer, number of significant digits to print (default: 4)
#' @param ... additional arguments passed to print methods
#' @export
print.mvlnc <- function(x, digits = 4, ...) {
  cat("\nClustered Matrix-Variate Log-Normal Censored Model Fit\n")
  cat("------------------------------------------------------\n")
  cat(sprintf("Iterations to convergence: %d (%s)\n",
              x$iterations,
              if (x$converged) "Converged" else "Maximum iterations reached"))
  cat(sprintf("Marginal Log-Likelihood:   %.2f\n", x$loglik))
  cat(sprintf("Intra-Cluster Corr (rho):  %.*f\n\n", digits, x$rho))

  cat("Estimated Regression Matrix B (p x r):\n")
  print(round(x$B, digits))

  cat("\nEstimated Residual Covariance Matrix Sigma (p x p):\n")
  print(round(x$Sigma, digits))

  r12 <- x$Sigma[1, 2] / sqrt(x$Sigma[1, 1] * x$Sigma[2, 2])
  cat(sprintf("\nCross-Endpoint Latent Correlation r_12: %.*f\n", digits, r12))

  nat_corr <- natural_scale_correlation(x$Sigma)
  cat(sprintf("Natural-Scale Survival Correlation:     %.*f\n\n",
              digits, nat_corr$r_natural))
  invisible(x)
}

#' Extract Regression Coefficients
#'
#' @param object an object of class \code{"mvlnc"}
#' @param ... additional arguments
#' @return numeric matrix of regression coefficients B
#' @export
coef.mvlnc <- function(object, ...) {
  object$B
}

#' Extract Residual Covariance Matrix
#'
#' @param object an object of class \code{"mvlnc"}
#' @param ... additional arguments
#' @return numeric covariance matrix Sigma
#' @export
vcov.mvlnc <- function(object, ...) {
  object$Sigma
}

#' Summary Method for MVLNC Model Fits
#'
#' @param object an object of class \code{"mvlnc"}
#' @param boot_se optional data frame of bootstrap standard errors
#' @param ... additional arguments
#' @export
summary.mvlnc <- function(object, boot_se = NULL, ...) {
  p <- nrow(object$B)
  r <- ncol(object$B)

  ep_names <- c("Endpoint 1 (Allograft)", "Endpoint 2 (Mortality)")
  if (p > 2) ep_names <- paste("Endpoint", 1:p)

  cat("\n======================================================\n")
  cat("MVLNC Model Parameter Summary\n")
  cat("======================================================\n")

  for (j in 1:p) {
    cat(sprintf("\n--- %s ---\n", ep_names[j]))
    b_j <- object$B[j, ]
    tr_j <- exp(b_j)
    df_j <- data.frame(
      Estimate = round(b_j, 4),
      Time_Ratio = round(tr_j, 4)
    )
    rownames(df_j) <- if (!is.null(colnames(object$B))) {
      colnames(object$B)
    } else {
      paste0("X", 1:r)
    }
    print(df_j)
  }

  cat("\n--- Dependence Structure ---\n")
  cat(sprintf("Intra-Cluster Correlation (rho): %.4f\n", object$rho))
  nat <- natural_scale_correlation(object$Sigma)
  cat(sprintf("Latent Gaussian Correlation (r_12): %.4f\n", nat$r_latent))
  cat(sprintf("Natural-Scale Correlation:          %.4f\n\n", nat$r_natural))

  invisible(object)
}

#' Natural-Scale Correlation Conversion for Bivariate Log-Normal Distributions
#'
#' Converts the log-scale 2x2 covariance matrix Sigma to natural-scale
#' Pearson correlation between survival times T_1 = exp(Y_1) and T_2 = exp(Y_2).
#'
#' @param Sigma 2x2 covariance matrix on the log-survival scale
#' @return list containing:
#'   \item{r_latent}{Log-scale Pearson correlation}
#'   \item{r_natural}{Natural-scale Pearson correlation between survival times}
#' @export
natural_scale_correlation <- function(Sigma) {
  if (nrow(Sigma) != 2 || ncol(Sigma) != 2) {
    stop("Sigma must be a 2x2 matrix.")
  }

  sig11 <- Sigma[1, 1]
  sig22 <- Sigma[2, 2]
  sig12 <- Sigma[1, 2]

  r_latent <- sig12 / sqrt(sig11 * sig22)

  num <- exp(sig12) - 1
  den <- sqrt((exp(sig11) - 1) * (exp(sig22) - 1))
  r_natural <- num / den

  list(
    r_latent = r_latent,
    r_natural = r_natural
  )
}
