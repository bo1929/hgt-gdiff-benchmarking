library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggforce)

colors <- c("RANGER-DTL" = "black", "gdiff" = "#B2182B")
theme_ga <- theme_bw(base_size = 13) +
  theme(legend.position = "none",
        panel.grid.minor = element_blank())

# --- left: recall and F1 -----------------------------------------------------

recall_bins <- read.delim("analysis/data/gene_recall_5fpr_bins.tsv") %>%
  mutate(bin = factor(bin, levels = bin))
f1_bins <- read.delim("analysis/data/gene_tree_error_f1_bins.tsv") %>%
  mutate(bin = factor(bin, levels = bin))
recall_1pct <- read.delim("analysis/data/gene_recall_1pct_bins.tsv") %>%
  mutate(bin = factor(bin, levels = levels(recall_bins$bin)))
f1_1pct <- read.delim("analysis/data/gene_tree_error_f1_1pct_bins.tsv") %>%
  mutate(bin = factor(bin, levels = levels(f1_bins$bin)))

recall_data <- recall_bins %>%
  pivot_longer(cols = c(ranger_recall_bp, gdiff_recall_bp),
               names_to = "tool", values_to = "recall") %>%
  mutate(tool = factor(ifelse(tool == "gdiff_recall_bp", "gdiff", "RANGER-DTL"),
                       levels = c("RANGER-DTL", "gdiff")))

f1_data <- f1_bins %>%
  pivot_longer(cols = c(ranger_f1_bp, gdiff_f1_bp),
               names_to = "tool", values_to = "f1") %>%
  mutate(tool = factor(ifelse(tool == "gdiff_f1_bp", "gdiff", "RANGER-DTL"),
                       levels = c("RANGER-DTL", "gdiff")))

p_recall <- ggplot(recall_data, aes(bin, recall, colour = tool, group = tool)) +
  geom_line(linewidth = 0.75) +
  geom_line(data = recall_1pct, aes(bin, gdiff_recall_bp, group = 1),
            inherit.aes = FALSE, colour = colors[["gdiff"]],
            linetype = "dashed", linewidth = 0.75) +
  geom_line(data = recall_1pct, aes(bin, ranger_recall_bp, group = 1),
            inherit.aes = FALSE, colour = colors[["RANGER-DTL"]],
            linetype = "dashed", linewidth = 0.75) +
  geom_point(size = 2.2) +
  geom_point(data = recall_1pct, aes(bin, gdiff_recall_bp, group = 1),
             inherit.aes = FALSE, colour = colors[["gdiff"]], size = 2.2) +
  geom_point(data = recall_1pct, aes(bin, ranger_recall_bp, group = 1),
             inherit.aes = FALSE, colour = colors[["RANGER-DTL"]], size = 2.2) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.2)) +
  coord_cartesian(ylim = c(0, 1.02)) +
  labs(x = "Gene tree to species tree change (%)",
       y = "Recall (bp)",
       subtitle = "5% FPR (- - 1% FPR)") +
  theme_ga +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        plot.subtitle = element_text(size = 11))

p_f1 <- ggplot(f1_data, aes(bin, f1, colour = tool, group = tool)) +
  geom_line(linewidth = 0.75) +
  geom_line(data = f1_1pct, aes(bin, gdiff_f1_bp, group = 1),
            inherit.aes = FALSE, colour = colors[["gdiff"]],
            linetype = "dashed", linewidth = 0.75) +
  geom_line(data = f1_1pct, aes(bin, ranger_f1_bp, group = 1),
            inherit.aes = FALSE, colour = colors[["RANGER-DTL"]],
            linetype = "dashed", linewidth = 0.75) +
  geom_point(size = 2.2) +
  geom_point(data = f1_1pct, aes(bin, gdiff_f1_bp, group = 1),
             inherit.aes = FALSE, colour = colors[["gdiff"]], size = 2.2) +
  geom_point(data = f1_1pct, aes(bin, ranger_f1_bp, group = 1),
             inherit.aes = FALSE, colour = colors[["RANGER-DTL"]], size = 2.2) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 0.6, 0.2)) +
  coord_cartesian(ylim = c(0, 0.7)) +
  labs(x = "Gene tree estimation error (nRF)",
       y = "F1 (bp)") +
  theme_ga +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))


# --- right: ROC --------------------------------------------------------------

points <- read.delim("analysis/data/overall_roc_points.tsv")
metrics <- read.delim("analysis/data/overall_metrics.tsv")
points$zoom_only <- NA
points$method <- factor(points$method, levels = c("RANGER-DTL", "gdiff"))

tpr1 <- setNames(metrics$tpr_at_fpr_1pct, metrics$method)
tpr5 <- setNames(metrics$tpr_at_fpr_5pct, metrics$method)
cut <- points[points$method == "gdiff" & abs(points$threshold - 0.10) < 1e-9, ]
cut$zoom_only <- FALSE

ranger_call <- data.frame(
  fpr = metrics$call_fpr[metrics$method == "RANGER-DTL"],
  tpr = metrics$call_tpr[metrics$method == "RANGER-DTL"],
  zoom_only = FALSE
)

zoom_pts <- data.frame(
  method = factor(rep(c("RANGER-DTL", "gdiff"), each = 2), levels = levels(points$method)),
  fpr = rep(c(0.01, 0.05), 2),
  tpr = c(tpr1[["RANGER-DTL"]], tpr5[["RANGER-DTL"]], tpr1[["gdiff"]], tpr5[["gdiff"]]),
  zoom_only = TRUE
)
zoom_pts$label <- sprintf("%.3f", zoom_pts$tpr)
zoom_pts$hj <- c(-0.2, 1.1, -0.2, 1.1)
zoom_pts$vj <- c(1.25, 2, 1.25, 1.75)

vlines <- data.frame(x = c(0.01, 0.05), zoom_only = TRUE)
vlabels <- data.frame(x = c(0.005, 0.045), y = 0.73, label = c("1%", "5%"), zoom_only = TRUE)
cut_label <- data.frame(x = cut$fpr + 0.036, y = cut$tpr - 0.10, zoom_only = FALSE)
cut_arrow <- data.frame(x = cut$fpr + 0.032, y = cut$tpr - 0.088, xend = cut$fpr + 0.008, yend = cut$tpr - 0.026, zoom_only = FALSE)
ranger_label <- data.frame(x = 0.15, y = 0.50, zoom_only = FALSE)
ranger_arrow <- data.frame(x = 0.143, y = 0.518, xend = ranger_call$fpr + 0.012, yend = ranger_call$tpr - 0.02, zoom_only = FALSE)

p_roc <- ggplot(points, aes(fpr, tpr, colour = method)) +
  geom_line(linewidth = 0.75) +
  annotate("segment", x = 0, y = 0, xend = 1, yend = 1,
           linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_vline(data = vlines, aes(xintercept = x), linetype = "dotted",
             colour = "grey55", linewidth = 0.4) +
  geom_point(data = zoom_pts, aes(fpr, tpr, colour = method),
             size = 2.2, show.legend = FALSE) +
  geom_text(data = zoom_pts,
            aes(fpr, tpr, label = label, hjust = hj, vjust = vj),
            colour = "black", size = 2.9, show.legend = FALSE) +
  geom_text(data = vlabels, aes(x, y, label = label),
            vjust = 1.2, hjust = -0.3, colour = "grey35", size = 2.9,
            inherit.aes = FALSE) +
  geom_point(data = cut, aes(fpr, tpr), colour = "#B2182B", fill = "white",
             shape = 21, size = 3, stroke = 0.9, show.legend = FALSE) +
  geom_point(data = ranger_call, aes(fpr, tpr), colour = colors[["RANGER-DTL"]], fill = "white",
             shape = 21, size = 3, stroke = 0.9, show.legend = FALSE) +
  geom_text(data = cut_label, aes(x, y), label = "10% tail probability",
            hjust = 0, size = 3.1, inherit.aes = FALSE) +
  geom_segment(data = cut_arrow, aes(x, y, xend = xend, yend = yend),
               inherit.aes = FALSE, linewidth = 0.75, colour = colors[["gdiff"]],
               arrow = arrow(length = unit(0.1, "cm"))) +
  geom_text(data = ranger_label, aes(x, y), label = "S<0.5",
            hjust = 0, size = 3.1, inherit.aes = FALSE) +
  geom_segment(data = ranger_arrow, aes(x, y, xend = xend, yend = yend),
               inherit.aes = FALSE, linewidth = 0.75, colour = colors[["RANGER-DTL"]],
               arrow = arrow(length = unit(0.1, "cm"))) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  labs(x = "False positive rate", y = "True positive rate") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none",
        panel.grid.minor = element_blank(),
        strip.text = element_blank(),
        plot.margin = margin(5, 8, 5, 5)) +
  facet_zoom(xlim = c(0, 0.05), ylim = c(0, 0.75), zoom.size = 0.65,
             show.area = F, horizontal = FALSE, split = F, zoom.data = zoom_only)

# --- horizontal combination --------------------------------------------------

legend_data <- data.frame(
  x = rep(1:2, 2),
  y = 1,
  tool = factor(rep(c("gdiff", "RANGER-DTL"), each = 2), levels = c("gdiff", "RANGER-DTL"))
)
legend_plot <- ggplot(legend_data, aes(x, y, colour = tool)) +
  geom_line(linewidth = 1.5) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom", legend.title = element_blank())
legend <- cowplot::get_legend(legend_plot)

# resource panels (shared with resource_use.R); placed to the right
source("analysis/scripts/resource_panels.R")
resource <- p_cpu / p_mem

left <- p_recall / plot_spacer() / p_f1 + plot_layout(heights =  c(1, 0.005, 1))
combined <- (
  ((p_roc | left) | plot_spacer() | resource) + plot_layout(widths = c(1, 1, 0.01, 0.175))
             )  / plot_spacer() / wrap_elements(legend) + plot_layout(heights = c(1, 0.001, 0.01))
combined

ggsave("analysis/figures/Figure3-mid.pdf", combined, width = 9, height = 5.4, device = "pdf")