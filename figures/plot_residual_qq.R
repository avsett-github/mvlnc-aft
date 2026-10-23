# ==============================================================================
# Figure 3: Marginal Randomized-Normal Residual Q-Q Diagnostics
# Description: Generates publication-quality two-panel Q-Q diagnostic plot
#              for (a) Allograft Failure and (b) Patient Mortality in the
#              New England kidney transplant analysis across 20 randomizations.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

find_data_file <- function(fname) {
  candidates <- c(
    file.path("data", fname),
    file.path("..", "data", fname),
    file.path(".", fname)
  )
  for (cand in candidates) {
    if (file.exists(cand)) return(normalizePath(cand))
  }
  stop(sprintf("Data file %s not found in standard locations.", fname))
}

input <- find_data_file("exploratory_marginal_qq_curves.csv")
out_dir <- if (dir.exists("figures")) "figures" else "."

qq <- read.csv(input, stringsAsFactors = FALSE)
endpoints <- c("Allograft failure", "Patient mortality")

stopifnot(
  nrow(qq) == 2L * 20L * 199L,
  setequal(unique(qq$endpoint), endpoints),
  all(is.finite(qq$x)),
  all(is.finite(qq$y))
)

pub_theme <- theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold", size = 13, hjust = 0.5, margin = margin(b = 6)
    ),
    axis.title.x = element_text(
      face = "bold", size = 11, margin = margin(t = 6)
    ),
    axis.title.y = element_text(
      face = "bold", size = 11, margin = margin(r = 6)
    ),
    axis.text = element_text(color = "black", size = 10),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.position = "bottom",
    legend.key.width = grid::unit(1.1, "cm"),
    legend.box.margin = margin(t = 2, b = 4),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

keys <- c("Randomized residual quantiles", "Standard normal reference")
limits <- range(c(qq$x, qq$y)) + c(-0.15, 0.15)
reference <- data.frame(x = limits, y = limits)

make_panel <- function(ep, title) {
  d <- qq[qq$endpoint == ep, ]
  ggplot(d, aes(x, y)) +
    geom_line(
      aes(group = draw, colour = "Randomized residual quantiles",
          linetype = "Randomized residual quantiles"),
      alpha = 0.22, linewidth = 0.55
    ) +
    geom_line(
      data = reference,
      aes(x, y, colour = "Standard normal reference",
          linetype = "Standard normal reference"),
      inherit.aes = FALSE, linewidth = 0.9
    ) +
    scale_colour_manual(
      values = setNames(c("#2b5c8f", "#e69f00"), keys), breaks = keys
    ) +
    scale_linetype_manual(
      values = setNames(c("solid", "dotdash"), keys), breaks = keys
    ) +
    guides(
      linetype = "none",
      colour = guide_legend(
        nrow = 1,
        override.aes = list(
          alpha = 1, linewidth = 0.9, linetype = c("solid", "dotdash")
        )
      )
    ) +
    coord_fixed(ratio = 1, xlim = limits, ylim = limits, expand = FALSE) +
    labs(
      title = title,
      x = "Standard normal quantile",
      y = "Residual quantile"
    ) +
    pub_theme
}

p1 <- make_panel(endpoints[1], "(a) Allograft Failure")
p2 <- make_panel(endpoints[2], "(b) Patient Mortality")
figure <- (p1 | p2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

pdf_file <- file.path(out_dir, "figure3_residual_qq.pdf")
png_file <- file.path(out_dir, "figure3_residual_qq.png")

ggsave(pdf_file, figure, width = 9, height = 4.8, device = cairo_pdf)
ggsave(png_file, figure, width = 9, height = 4.8, dpi = 300)

cat(sprintf("Successfully generated Figure 3 in %s\n", pdf_file))
