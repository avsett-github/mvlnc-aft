# Generate Figure 4 in main text: center-level Mahalanobis Q-Q plot.
suppressPackageStartupMessages(library(ggplot2))

resolve_repo_path <- function(rel_path) {
  if (file.exists(rel_path)) return(rel_path)
  up <- file.path("..", rel_path)
  if (file.exists(up)) return(up)
  stop("File not found: ", rel_path)
}

res_path <- resolve_repo_path(
  file.path("simulation", "results", "Region1_Residual_QQ_Summary.rds")
)
out_dir <- if (dir.exists("figures")) "figures" else "."
out_pdf <- file.path(out_dir, "figure3_residual_qq.pdf")

result <- readRDS(res_path)
scores <- result$scores
stopifnot(nrow(scores) == 100L, ncol(scores) == 16L,
          all(is.finite(scores)), result$primary_completion == 1L)

x <- qnorm((seq_len(ncol(scores)) - 0.5) / ncol(scores))
curves <- do.call(rbind, lapply(seq_len(nrow(scores)), function(i) {
  data.frame(x = x, y = sort(scores[i, ]), completion = i)
}))
primary <- curves[curves$completion == 1L, ]
labels <- c("First completion", "100 completions", "Normal reference")
colors <- setNames(c("#2b5c8f", "#2b5c8f", "#e69f00"), labels)

p <- ggplot() +
  geom_abline(aes(intercept = 0, slope = 1, colour = labels[3L]),
              linewidth = 0.8, linetype = "dotdash") +
  geom_line(data = curves,
            aes(x, y, group = completion, colour = labels[2L]),
            alpha = 0.085, linewidth = 0.35) +
  geom_point(data = primary, aes(x, y, colour = labels[1L]), size = 2.6) +
  scale_colour_manual(values = colors, breaks = labels) +
  guides(colour = guide_legend(
    nrow = 1, byrow = TRUE,
    override.aes = list(
      alpha = c(1, 0.35, 1),
      shape = c(16, NA, NA),
      linetype = c("blank", "solid", "dotdash")
    )
  )) +
  labs(x = "Standard normal quantile", y = "Transformed center distance") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA),
    axis.title = element_text(size = 11, face = "bold"),
    axis.text = element_text(size = 10, colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.key.width = grid::unit(1.3, "lines"),
    plot.margin = margin(8, 10, 5, 8)
  )

ggsave(out_pdf, p, width = 7.2, height = 5.5)
cat("Saved", out_pdf, "\n")
