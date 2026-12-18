# Overall target ROC: RANGER-DTL vs relaxed gdiff probes16.
# Main version: full ROC and low-FPR zoom side by side, using dplyr + ggplot2.
# Run from the project root in RStudio.

library(dplyr)
library(ggplot2)
library(patchwork)

points <- read.delim("analysis/data/overall_roc_points.tsv") %>%
  mutate(method = factor(method, levels = c("RANGER-DTL", "gdiff"))) %>%
  arrange(method, fpr, tpr)

metrics <- read.delim("analysis/data/overall_metrics.tsv")
tpr1 <- setNames(metrics$tpr_at_fpr_1pct, metrics$method)
tpr5 <- setNames(metrics$tpr_at_fpr_5pct, metrics$method)

colors <- c("RANGER-DTL" = "black", "gdiff" = "#B2182B")
cut <- points %>% filter(method == "gdiff", abs(threshold - 0.10) < 1e-9)

zoom_pts <- data.frame(
  method = factor(rep(c("RANGER-DTL", "gdiff"), each = 2), levels = c("RANGER-DTL", "gdiff")),
  fpr = rep(c(0.01, 0.05), 2),
  tpr = c(tpr1[["RANGER-DTL"]], tpr5[["RANGER-DTL"]], tpr1[["gdiff"]], tpr5[["gdiff"]])
)

theme_roc <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        panel.grid.minor = element_blank(),
        plot.margin = margin(5, 8, 5, 5))

curve_scale <- scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"))

p_full <- ggplot(points, aes(fpr, tpr, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_line(linewidth = 0.75) +
  geom_point(data = cut, shape = 21, fill = "white", colour = "#B2182B", size = 3, stroke = 0.9) +
  annotate("text", x = 0.02, y = 0.95, label = "10% tail prob cutoff", hjust = 0, size = 3) +
  annotate("segment", x = 0.22, y = 0.93, xend = cut$fpr, yend = cut$tpr,
           colour = "grey30", linewidth = 0.35,
           arrow = arrow(length = unit(0.12, "cm"))) +
  scale_x_continuous(breaks = seq(0, 1, 0.2)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(x = "False positive rate", y = "True positive rate") +
  curve_scale + theme_roc

p_zoom <- ggplot(points, aes(fpr, tpr, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = c(0.01, 0.05), linetype = 3, colour = "grey65", linewidth = 0.4) +
  geom_line(linewidth = 0.75) +
  geom_point(data = zoom_pts, size = 2.2, show.legend = FALSE) +
  annotate("text", x = 0.0005, y = 0.97,
           label = sprintf("TPR @ 1%% FPR: gdiff %.3f | RANGER-DTL %.3f",
                           tpr1[["gdiff"]], tpr1[["RANGER-DTL"]]),
           hjust = 0, size = 2.8) +
  annotate("text", x = 0.0005, y = 0.90,
           label = sprintf("TPR @ 5%% FPR: gdiff %.3f | RANGER-DTL %.3f",
                           tpr5[["gdiff"]], tpr5[["RANGER-DTL"]]),
           hjust = 0, size = 2.8) +
  scale_x_continuous(breaks = seq(0, 0.05, 0.01)) +
  coord_cartesian(xlim = c(0, 0.055), ylim = c(0, 1), expand = FALSE) +
  labs(x = "False positive rate", y = "True positive rate") +
  curve_scale + theme_roc

combined <- (p_full + p_zoom + plot_layout(guides = "collect")) & theme(legend.position = "bottom")
ggsave("analysis/figures/overall_roc.pdf", combined, width = 10, height = 5.0, device = "pdf")