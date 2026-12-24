# Generate Figure 2 in main text: covariance misspecification robustness.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

resolve_repo_path <- function(rel_path) {
  if (file.exists(rel_path)) return(rel_path)
  up <- file.path("..", rel_path)
  if (file.exists(up)) return(up)
  stop("File not found: ", rel_path)
}

csv_path <- resolve_repo_path(
  file.path("simulation", "results", "Misspecification_Replicates_Summary.csv")
)
fig_dir <- if (dir.exists("figures")) "figures" else "."
out_pdf <- file.path(fig_dir, "figure2_covariance_recovery.pdf")

df_reps <- read.csv(csv_path, stringsAsFactors = FALSE)
df_reps$delta_fac <- factor(
  sprintf("delta == %.1f", df_reps$delta),
  levels = c("delta == 0.0", "delta == 0.5", "delta == 1.0")
)

cens_colors <- c(
  "delta == 0.0" = "#1b9e77",
  "delta == 0.5" = "#e69f00",
  "delta == 1.0" = "#d95f02"
)

pub_theme <- theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5,
                              margin = margin(b = 6)),
    axis.title.x = element_text(face = "bold", size = 11,
                                margin = margin(t = 6)),
    axis.title.y = element_text(face = "bold", size = 11,
                                margin = margin(r = 6)),
    axis.text = element_text(color = "black", size = 10),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

with_utf8_labels <- function(expr) {
  prev <- Sys.getlocale("LC_CTYPE")
  on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", prev)), add = TRUE)
  if (!isTRUE(l10n_info()[["UTF-8"]])) {
    cands <- if (.Platform$OS.type == "windows") {
      c("English_United States.utf8", ".UTF-8")
    } else {
      c("C.UTF-8", "en_US.UTF-8")
    }
    for (cand in cands) {
      suppressWarnings(Sys.setlocale("LC_CTYPE", cand))
      if (isTRUE(l10n_info()[["UTF-8"]])) break
    }
  }
  force(expr)
}

with_utf8_labels({
  p1 <- ggplot(df_reps, aes(x = delta_fac, y = frob_B, fill = delta_fac)) +
    geom_boxplot(width = 0.55, outlier.size = 0.8, outlier.alpha = 0.6,
                 linewidth = 0.4) +
    scale_x_discrete(labels = scales::parse_format()) +
    scale_fill_manual(values = cens_colors) +
    pub_theme +
    labs(
      title = expression(bold("(a) Regression Matrix ") ~ bold(B)),
      x = expression(paste("Degree of Misspecification (", delta, ")")),
      y = expression(paste("Frobenius Error  ||", hat(bold(B)) - bold(B)[0],
                           "||"[F]))
    )

  p2 <- ggplot(df_reps, aes(x = delta_fac, y = frob_Sigma, fill = delta_fac)) +
    geom_boxplot(width = 0.55, outlier.size = 0.8, outlier.alpha = 0.6,
                 linewidth = 0.4) +
    scale_x_discrete(labels = scales::parse_format()) +
    scale_fill_manual(values = cens_colors) +
    pub_theme +
    labs(
      title = expression(bold("(b) Within-Subject Covariance ") ~
                         bold("\u03a3")),
      x = expression(paste("Degree of Misspecification (", delta, ")")),
      y = expression(paste("Frobenius Error  ||",
                           hat(bold("\u03a3")) - bold("\u03a3")[0], "||"[F]))
    )

  p3 <- ggplot(df_reps, aes(x = delta_fac, y = frob_A, fill = delta_fac)) +
    geom_boxplot(width = 0.55, outlier.size = 0.8, outlier.alpha = 0.6,
                 linewidth = 0.4) +
    scale_x_discrete(labels = scales::parse_format()) +
    scale_fill_manual(values = cens_colors) +
    pub_theme +
    labs(
      title = expression(bold("(c) Between-Subject Covariance ") ~
                         bold(A)[delta]),
      x = expression(paste("Degree of Misspecification (", delta, ")")),
      y = expression(paste("Frobenius Error  ||",
                           hat(rho) * hat(bold("\u03a3")) - bold(A)[delta],
                           "||"[F]))
    )

  p4 <- ggplot(df_reps, aes(x = delta_fac, y = rho_hat, fill = delta_fac)) +
    geom_hline(yintercept = 0.10, linetype = "dashed", color = "red",
               linewidth = 0.8) +
    geom_boxplot(width = 0.55, outlier.size = 0.8, outlier.alpha = 0.6,
                 linewidth = 0.4) +
    scale_x_discrete(labels = scales::parse_format()) +
    scale_fill_manual(values = cens_colors) +
    pub_theme +
    annotate("text", x = 0.65, y = 0.107, label = "True ~ rho == 0.10",
             parse = TRUE, color = "red", size = 3.6, hjust = 0) +
    labs(
      title = expression(bold("(d) Intra-Cluster Correlation ") ~ bold(rho)),
      x = expression(paste("Degree of Misspecification (", delta, ")")),
      y = expression("Estimated Intra-Cluster Correlation (" * hat(rho) * ")")
    )

  fig <- (p1 | p2 | p3 | p4)
  ggsave(out_pdf, fig, width = 16, height = 4.5, device = cairo_pdf)
  cat("Saved", out_pdf, "\n")
})
