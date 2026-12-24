# Generate simulation figures (Main Fig 1 and Supplement Figs S1-S6).
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

resolve_repo_path <- function(rel_path) {
  if (file.exists(rel_path)) return(rel_path)
  up <- file.path("..", rel_path)
  if (file.exists(up)) return(up)
  stop("File not found: ", rel_path)
}

csv_path <- resolve_repo_path(
  file.path("simulation", "results", "Simulation_Replicates_Summary.csv")
)
fig_dir <- if (dir.exists("figures")) "figures" else "."
df <- read.csv(csv_path, stringsAsFactors = FALSE)

# Ensure UTF-8 LC_CTYPE on Windows so bold Sigma symbols render cleanly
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

frob_B_true <- sqrt(sum(c(2.00, -0.30, -0.50, 2.50, -0.45, -0.25)^2))
frob_S_true <- sqrt(sum(c(1.00, 0.50, 0.50, 0.80)^2))

df <- df %>%
  mutate(
    K_factor = factor(paste0("K = ", K),
                      levels = c("K = 15", "K = 30", "K = 60")),
    Censoring = factor(paste0(round(100 * p_c_target), "%"),
                       levels = c("0%", "15%", "35%", "60%")),
    frob_B = sqrt((B11_hat - B11_true)^2 + (B12_hat - B12_true)^2 +
                  (B13_hat - B13_true)^2 + (B21_hat - B21_true)^2 +
                  (B22_hat - B22_true)^2 + (B23_hat - B23_true)^2),
    frob_Sigma = sqrt((Sigma11_hat - Sigma11_true)^2 +
                      (Sigma12_hat - Sigma12_true)^2 +
                      (Sigma21_hat - Sigma21_true)^2 +
                      (Sigma22_hat - Sigma22_true)^2),
    rel_frob_B = frob_B / frob_B_true,
    rel_frob_S = frob_Sigma / frob_S_true,
    rel_bias_B11 = (B11_hat - B11_true) / abs(B11_true) * 100,
    rel_bias_B12 = (B12_hat - B12_true) / abs(B12_true) * 100,
    rel_bias_B13 = (B13_hat - B13_true) / abs(B13_true) * 100,
    rel_bias_B21 = (B21_hat - B21_true) / abs(B21_true) * 100,
    rel_bias_B22 = (B22_hat - B22_true) / abs(B22_true) * 100,
    rel_bias_B23 = (B23_hat - B23_true) / abs(B23_true) * 100,
    rel_bias_S11 = (Sigma11_hat - Sigma11_true) / Sigma11_true * 100,
    rel_bias_S12 = (Sigma12_hat - Sigma12_true) / Sigma12_true * 100,
    rel_bias_S21 = (Sigma21_hat - Sigma21_true) / Sigma21_true * 100,
    rel_bias_S22 = (Sigma22_hat - Sigma22_true) / Sigma22_true * 100
  )

cens_colors <- c(
  "0%" = "#1b9e77", "15%" = "#2b5c8f", "35%" = "#e69f00", "60%" = "#d95f02"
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
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    legend.position = "bottom",
    legend.box.margin = margin(t = -4, b = 4),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

elem_theme <- theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0.5,
                              margin = margin(b = 4)),
    axis.title.x = element_text(face = "bold", size = 10,
                                margin = margin(t = 4)),
    axis.title.y = element_text(face = "bold", size = 10,
                                margin = margin(r = 4)),
    axis.text = element_text(color = "black", size = 9),
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7)
  )

make_panel <- function(data, y_var, true_val, title_expr, y_label,
                       theme_use = elem_theme) {
  ggplot(data, aes(x = K_factor, y = .data[[y_var]], fill = Censoring)) +
    geom_hline(yintercept = true_val, linetype = "dashed", color = "red",
               linewidth = 0.75) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.7, outlier.alpha = 0.5, linewidth = 0.35) +
    scale_fill_manual(values = cens_colors) +
    labs(title = title_expr, x = "Number of Clusters (K)", y = y_label,
         fill = "Right-Censoring Proportion:") +
    theme_use
}

save_grid_pdf <- function(fname, plt, w, h) {
  path <- file.path(fig_dir, fname)
  ggsave(path, plot = plt, width = w, height = h, device = cairo_pdf)
  cat("Saved", path, "\n")
}

with_utf8_labels({
  # Main Figure 1: 1x3 overview strip
  p_B <- ggplot(df, aes(x = K_factor, y = frob_B, fill = Censoring)) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.8, outlier.alpha = 0.6, linewidth = 0.4) +
    scale_fill_manual(values = cens_colors) +
    labs(title = expression(bold("(a) Regression Matrix ") ~ bold(B)),
         x = "Number of Clusters (K)",
         y = expression(paste("Frobenius Error  ||", hat(bold(B)) - bold(B)[0],
                              "||"[F])),
         fill = "Right-Censoring Proportion:") +
    pub_theme

  p_S <- ggplot(df, aes(x = K_factor, y = frob_Sigma, fill = Censoring)) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.8, outlier.alpha = 0.6, linewidth = 0.4) +
    scale_fill_manual(values = cens_colors) +
    labs(title = expression(bold("(b) Covariance Matrix ") ~ bold("\u03a3")),
         x = "Number of Clusters (K)",
         y = expression(paste("Frobenius Error  ||",
                              hat(bold("\u03a3")) - bold("\u03a3")[0],
                              "||"[F])),
         fill = "Right-Censoring Proportion:") +
    pub_theme

  p_rho <- ggplot(df, aes(x = K_factor, y = rho_hat, fill = Censoring)) +
    geom_hline(yintercept = 0.10, linetype = "dashed", color = "red",
               linewidth = 0.8) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.8, outlier.alpha = 0.6, linewidth = 0.4) +
    scale_fill_manual(values = cens_colors) +
    scale_y_continuous(breaks = seq(0.00, 0.20, by = 0.02),
                       limits = c(0.01, 0.19)) +
    annotate("text", x = 0.65, y = 0.107, label = "True ~ rho == 0.10",
             parse = TRUE, color = "red", size = 3.6, hjust = 0) +
    labs(title = expression(bold("(c) Intra-Cluster Correlation ") ~ bold(rho)),
         x = "Number of Clusters (K)",
         y = expression("Estimated Intra-Cluster Correlation (" *
                        hat(rho) * ")"),
         fill = "Right-Censoring Proportion:") +
    pub_theme

  fig1 <- (p_B + p_S + p_rho) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  save_grid_pdf("figure1_simulation_boxplots_1x3.pdf", fig1, 14, 5)

  # Supplement Figure S1: Element-wise B
  fig_B <- (
    make_panel(df, "B11_hat", 2.00,
               expression(bold(B)[11] * ": Endpoint 1 Intercept (True = 2.00)"),
               expression("Estimated " * hat(B)[11])) +
    make_panel(
      df, "B12_hat", -0.30,
      expression(bold(B)[12] * ": Endpoint 1 Continuous (True = -0.30)"),
      expression("Estimated " * hat(B)[12])
    ) +
    make_panel(df, "B13_hat", -0.50,
               expression(bold(B)[13] * ": Endpoint 1 Binary (True = -0.50)"),
               expression("Estimated " * hat(B)[13]))
  ) / (
    make_panel(df, "B21_hat", 2.50,
               expression(bold(B)[21] * ": Endpoint 2 Intercept (True = 2.50)"),
               expression("Estimated " * hat(B)[21])) +
    make_panel(
      df, "B22_hat", -0.45,
      expression(bold(B)[22] * ": Endpoint 2 Continuous (True = -0.45)"),
      expression("Estimated " * hat(B)[22])
    ) +
    make_panel(df, "B23_hat", -0.25,
               expression(bold(B)[23] * ": Endpoint 2 Binary (True = -0.25)"),
               expression("Estimated " * hat(B)[23]))
  ) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_grid_pdf("figure2_elementwise_B.pdf", fig_B, 12, 7.5)

  # Supplement Figure S2: Element-wise Sigma
  fig_S <- (
    make_panel(
      df, "Sigma11_hat", 1.00,
      expression(bold(Sigma)[11] * " (Endpoint 1 Variance, True = 1.00)"),
      expression("Estimated " * hat(Sigma)[11])
    ) +
    make_panel(df, "Sigma12_hat", 0.50,
               expression(bold(Sigma)[12] * " (Covariance, True = 0.50)"),
               expression("Estimated " * hat(Sigma)[12]))
  ) / (
    make_panel(df, "Sigma21_hat", 0.50,
               expression(bold(Sigma)[21] * " (Covariance, True = 0.50)"),
               expression("Estimated " * hat(Sigma)[21])) +
    make_panel(
      df, "Sigma22_hat", 0.80,
      expression(bold(Sigma)[22] * " (Endpoint 2 Variance, True = 0.80)"),
      expression("Estimated " * hat(Sigma)[22])
    )
  ) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_grid_pdf("figure3_elementwise_Sigma.pdf", fig_S, 9.5, 7.5)

  # Supplement Figure S3: Relative bias B
  fig_rel_B <- (
    make_panel(df, "rel_bias_B11", 0,
               expression(bold(B)[11] * ": Endpoint 1 Intercept Rel Bias (%)"),
               "Relative Bias (%)") +
    make_panel(df, "rel_bias_B12", 0,
               expression(bold(B)[12] * ": Endpoint 1 Continuous Rel Bias (%)"),
               "Relative Bias (%)") +
    make_panel(df, "rel_bias_B13", 0,
               expression(bold(B)[13] * ": Endpoint 1 Binary Rel Bias (%)"),
               "Relative Bias (%)")
  ) / (
    make_panel(df, "rel_bias_B21", 0,
               expression(bold(B)[21] * ": Endpoint 2 Intercept Rel Bias (%)"),
               "Relative Bias (%)") +
    make_panel(df, "rel_bias_B22", 0,
               expression(bold(B)[22] * ": Endpoint 2 Continuous Rel Bias (%)"),
               "Relative Bias (%)") +
    make_panel(df, "rel_bias_B23", 0,
               expression(bold(B)[23] * ": Endpoint 2 Binary Rel Bias (%)"),
               "Relative Bias (%)")
  ) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_grid_pdf("figure6_relative_bias_B.pdf", fig_rel_B, 12, 7.5)

  # Supplement Figure S4: Relative bias Sigma
  fig_rel_S <- (
    make_panel(df, "rel_bias_S11", 0,
               expression(bold(Sigma)[11] * " Relative Bias (%)"),
               "Relative Bias (%)") +
    make_panel(df, "rel_bias_S12", 0,
               expression(bold(Sigma)[12] * " Relative Bias (%)"),
               "Relative Bias (%)")
  ) / (
    make_panel(df, "rel_bias_S21", 0,
               expression(bold(Sigma)[21] * " Relative Bias (%)"),
               "Relative Bias (%)") +
    make_panel(df, "rel_bias_S22", 0,
               expression(bold(Sigma)[22] * " Relative Bias (%)"),
               "Relative Bias (%)")
  ) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_grid_pdf("figure5_relative_bias_Sigma.pdf", fig_rel_S, 9.5, 7.5)

  # Supplement Figure S5: Relative Frobenius errors
  y_rf_B <- expression("Relative Frobenius Error  " * symbol("\174") *
                       symbol("\174") * hat(bold(B)) - bold(B)[0] *
                       symbol("\174") * symbol("\174")[F] / symbol("\174") *
                       symbol("\174") * bold(B)[0] * symbol("\174") *
                       symbol("\174")[F])
  y_rf_S <- expression("Relative Frobenius Error  " * symbol("\174") *
                       symbol("\174") * hat(bold("\u03a3")) -
                       bold("\u03a3")[0] * symbol("\174") * symbol("\174")[F] /
                       symbol("\174") * symbol("\174") * bold("\u03a3")[0] *
                       symbol("\174") * symbol("\174")[F])

  p_rf_B <- ggplot(df, aes(x = K_factor, y = rel_frob_B, fill = Censoring)) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.7, outlier.alpha = 0.5, linewidth = 0.35) +
    scale_fill_manual(values = cens_colors) +
    labs(title = expression(bold("(a) Location Matrix ") ~ bold(B)),
         x = "Number of Clusters (K)", y = y_rf_B,
         fill = "Right-Censoring Proportion:") +
    elem_theme

  p_rf_S <- ggplot(df, aes(x = K_factor, y = rel_frob_S, fill = Censoring)) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.7, outlier.alpha = 0.5, linewidth = 0.35) +
    scale_fill_manual(values = cens_colors) +
    labs(title = expression(bold("(b) Covariance Matrix ") ~ bold("\u03a3")),
         x = "Number of Clusters (K)", y = y_rf_S,
         fill = "Right-Censoring Proportion:") +
    elem_theme

  fig_rf <- (p_rf_B + p_rf_S) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  save_grid_pdf("figure7_relative_frob_errors.pdf", fig_rf, 10, 4.5)

  # Supplement Figure S6: Computational performance (converged fits only)
  df_comp <- df[df$converged & is.finite(df$final_diff) &
                  df$final_diff < 1e-4, ]
  p_iters <- ggplot(df_comp, aes(x = K_factor, y = n_iters, fill = Censoring)) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.7, outlier.alpha = 0.5, linewidth = 0.35) +
    scale_fill_manual(values = cens_colors) +
    labs(title = "(a) ECM Iterations to Convergence",
         x = "Number of Clusters (K)", y = "Number of Iterations",
         fill = "Right-Censoring Proportion:") +
    elem_theme

  p_time <- ggplot(df_comp, aes(x = K_factor, y = runtime_sec / 60,
                                fill = Censoring)) +
    geom_boxplot(width = 0.65, position = position_dodge(0.75),
                 outlier.size = 0.7, outlier.alpha = 0.5, linewidth = 0.35) +
    scale_fill_manual(values = cens_colors) +
    labs(title = "(b) Replicate Runtime (Minutes)",
         x = "Number of Clusters (K)", y = "Runtime per Replicate (Mins)",
         fill = "Right-Censoring Proportion:") +
    elem_theme

  fig_comp <- (p_iters + p_time) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  save_grid_pdf("figure4_computational_performance.pdf", fig_comp, 10, 4.5)
})
