library(ggplot2)
library(ggforce)

points <- read.delim("analysis/data/overall_roc_points.tsv")
metrics <- read.delim("analysis/data/overall_metrics.tsv")
points$zoom_only <- NA
points$method <- factor(points$method, levels = c("RANGER-DTL", "gdiff"))

colors <- c("RANGER-DTL" = "black", "gdiff" = "#B2182B")
tpr1 <- setNames(metrics$tpr_at_fpr_1pct, metrics$method)
tpr5 <- setNames(metrics$tpr_at_fpr_5pct, metrics$method)

cut <- points[points$method == "gdiff" & abs(points$threshold - 0.10) < 1e-9, ]
cut$zoom_only <- FALSE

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

cut_label <- data.frame(x = 0.24, y = 0.64, zoom_only = FALSE)
cut_arrow <- data.frame(x = 0.23, y = 0.63, xend = cut$fpr+0.02, yend = cut$tpr-0.015, zoom_only = FALSE)

ggplot(points, aes(fpr, tpr, colour = method)) +
  geom_line(linewidth = 0.75) +
  annotate("segment", x = 0, y = 0, xend = 1, yend = 1,
           linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_vline(data = vlines, aes(xintercept = x), linetype = "dotted",
             colour = "grey55", linewidth = 0.4) +
  geom_point(data = zoom_pts, aes(fpr, tpr, colour = method),
             size = 2.2, show.legend = FALSE) +
  geom_text(data = zoom_pts,
            aes(fpr, tpr, label = label, hjust = hj, vjust=vj),
            colour = "black", size = 2.8,
            show.legend = FALSE) +
  geom_text(data = vlabels, aes(x, y, label = label),
            vjust = 1.2, hjust = -0.3, colour = "grey35", size = 2.8,
            inherit.aes = FALSE) +
  geom_point(data = cut, aes(fpr, tpr), colour = "#B2182B", fill = "white",
             shape = 21, size = 3, stroke = 0.9, show.legend = FALSE) +
  geom_text(data = cut_label, aes(x, y), label = "10% tail probability",
            hjust = 0, size = 3, inherit.aes = FALSE) +
  geom_segment(data = cut_arrow, aes(x, y, xend = xend, yend = yend),
               inherit.aes = FALSE, linewidth = 0.75, colour = "grey30",
               arrow = arrow(length = unit(0.12, "cm"))) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  labs(x = "False positive rate", y = "True positive rate") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        strip.text = element_blank(),
        plot.margin = margin(5, 8, 5, 5)) +
  facet_zoom(xlim = c(0, 0.05), ylim = c(0, 0.75), zoom.size = 0.5, show.area = F, horizontal = FALSE, split = F, zoom.data = zoom_only)

