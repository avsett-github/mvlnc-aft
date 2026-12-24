# Generate Figure 3 in main text: ragged 2 x n_k observation-status map.
suppressPackageStartupMessages(library(ggplot2))

resolve_repo_path <- function(rel_path) {
  if (file.exists(rel_path)) return(rel_path)
  up <- file.path("..", rel_path)
  if (file.exists(up)) return(up)
  stop("File not found: ", rel_path)
}

input <- resolve_repo_path(file.path("data", "Kidney_Prepared_Data_reg1.rds"))
out_dir <- if (dir.exists("figures")) "figures" else "."
out_pdf <- file.path(out_dir, "figure2_ragged_observation_map.pdf")

dat <- readRDS(input)
K <- length(dat$dados_list)
nk <- vapply(dat$dados_list, ncol, 1L)
stopifnot(K == 16L, length(dat$cc_list) == K, sum(nk) == 8730L)

center_order <- order(-nk, seq_len(K))
centers <- data.frame(
  k = center_order,
  center = sprintf("C%02d", center_order),
  n = nk[center_order],
  y = (K - seq_len(K)) * 3 + 1
)

rows <- list()
for (i in seq_len(K)) {
  k <- centers$k[i]
  delta <- dat$cc_list[[k]]
  pattern <- paste0(delta[1L, ], delta[2L, ])
  # Apply identical column permutation to both rows grouped by status
  perm <- order(match(pattern, c("00", "01", "10", "11")), seq_len(nk[k]))
  plotted <- delta[, perm, drop = FALSE]
  for (j in 1:2) {
    rows[[length(rows) + 1L]] <- data.frame(
      k = k, center = centers$center[i], n = nk[k], endpoint = j,
      column = seq_len(nk[k]), delta = as.integer(plotted[j, ]),
      y = centers$y[i] + c(0.42, -0.42)[j]
    )
  }
}
cells <- do.call(rbind, rows)
fill_colors <- c("Observed event" = "#2b5c8f", "Right-censored" = "#dedede")

# Combine adjacent equal-status cells into runs to avoid PDF antialias seams
split_cells <- split(cells, list(cells$k, cells$endpoint), drop = TRUE)
runs <- do.call(rbind, lapply(split_cells, function(z) {
  z <- z[order(z$column), ]
  r <- rle(z$delta)
  ends <- cumsum(r$lengths)
  data.frame(
    first = ends - r$lengths + 1L,
    last = ends,
    y = z$y[1L],
    status = factor(r$values, levels = c(0L, 1L), labels = names(fill_colors))
  )
}))

endpoint_rows <- do.call(rbind, lapply(seq_len(K), function(i) {
  data.frame(y = centers$y[i] + c(0.42, -0.42), label = c("A", "M"))
}))

small_k <- which.min(nk)
detail <- cells[cells$k == small_k, ]
detail$status <- factor(detail$delta, levels = c(0L, 1L),
                        labels = names(fill_colors))
detail$endpoint_label <- factor(detail$endpoint, levels = c(2L, 1L),
                                labels = c("Mortality", "Allograft"))

detail_plot <- ggplot(detail, aes(column, endpoint_label, fill = status)) +
  geom_tile(width = 1, height = 1, color = "white", linewidth = 0.45) +
  scale_fill_manual(values = fill_colors, drop = FALSE) +
  scale_x_continuous(breaks = seq_len(nk[small_k]),
                     limits = c(0.5, nk[small_k] + 0.5), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(title = sprintf("Detail: C%02d (%d recipients)", small_k, nk[small_k]),
       x = "Recipient column within center", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    legend.position = "none",
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 11, hjust = 0.5,
                              margin = margin(b = 7)),
    axis.title.x = element_text(size = 10, margin = margin(t = 5)),
    axis.text = element_text(color = "black", size = 9),
    axis.ticks = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(10, 15, 10, 15)
  )

center_labels <- paste0(
  "italic(n)[", centers$k, "] == \"",
  format(centers$n, big.mark = ",", trim = TRUE), "\""
)

figure <- ggplot(runs) +
  geom_rect(aes(xmin = first - 0.5, xmax = last + 0.5,
                ymin = y - 0.42, ymax = y + 0.42, fill = status),
            color = NA) +
  geom_rect(data = centers,
            aes(xmin = 0.5, xmax = n + 0.5, ymin = y - 0.84, ymax = y + 0.84),
            inherit.aes = FALSE, fill = NA, color = "grey35",
            linewidth = 0.25) +
  geom_segment(data = centers,
               aes(x = 0.5, xend = n + 0.5, y = y, yend = y),
               inherit.aes = FALSE, color = "white", linewidth = 0.35) +
  geom_text(data = endpoint_rows, aes(x = -19, y = y, label = label),
            inherit.aes = FALSE, size = 2.7, color = "grey25") +
  geom_text(data = centers,
            aes(x = n + 15, y = y, label = center_labels),
            inherit.aes = FALSE, hjust = 0, size = 3.0, color = "grey25",
            parse = TRUE) +
  scale_fill_manual(values = fill_colors, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 1200, 200), expand = c(0, 0)) +
  scale_y_continuous(breaks = centers$y, labels = centers$center,
                     expand = c(0, 0)) +
  coord_cartesian(xlim = c(-38, 1340), ylim = c(-0.5, max(centers$y) + 1.5),
                  clip = "off") +
  labs(
    title = "Paired endpoint observations across transplant centers",
    subtitle = "A: allograft failure     M: patient mortality",
    x = "Recipient column within center (grouped by joint censoring status)",
    y = "Center",
    fill = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5,
                              margin = margin(b = 7)),
    plot.subtitle = element_text(size = 11, hjust = 0.5,
                                 margin = margin(b = 12)),
    axis.title = element_text(face = "bold", size = 11),
    axis.title.x = element_text(margin = margin(t = 9)),
    axis.title.y = element_text(margin = margin(r = 9)),
    axis.text = element_text(color = "black", size = 10),
    axis.ticks.y = element_blank(),
    panel.border = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "grey94", linewidth = 0.35),
    axis.line.x = element_line(color = "grey45", linewidth = 0.35),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    legend.key.width = grid::unit(0.65, "cm"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(12, 14, 8, 10)
  ) +
  annotation_custom(ggplotGrob(detail_plot),
                    xmin = 510, xmax = 1305, ymin = 1, ymax = 12)

ggsave(out_pdf, figure, width = 9.5, height = 7.6,
       device = cairo_pdf, bg = "white")
cat("Saved", out_pdf, "\n")
