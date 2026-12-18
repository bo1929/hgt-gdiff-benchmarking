# Base-pair weighted F1 by gene tree estimation error (nRF).
# All target-pair genes; operating points at 5% FPR from the target bp ROC.
# RANGER-DTL score >= 0.6923; gdiff relaxed (probes 16) p_tail <= 0.024883.
# Run from the project root in RStudio.

library(dplyr)
library(tidyr)
library(ggplot2)

bins <- read.delim("analysis/data/gene_tree_error_f1_bins.tsv") %>%
  mutate(bin = factor(bin, levels = bin))

plot_data <- bins %>%
  pivot_longer(cols = c(ranger_f1_bp, gdiff_f1_bp),
               names_to = "tool", values_to = "f1") %>%
  mutate(tool = factor(ifelse(tool == "gdiff_f1_bp", "gdiff", "RANGER-DTL"),
                       levels = c("RANGER-DTL", "gdiff")))

colors <- c("RANGER-DTL" = "black", "gdiff" = "#B2182B")

p <- ggplot(plot_data, aes(bin, f1, colour = tool, group = tool)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 0.4, 0.1)) +
  coord_cartesian(ylim = c(0, 0.4)) +
  labs(x = "Gene tree estimation error (nRF)",
       y = "F1 (base-pair weighted)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        panel.grid.minor = element_blank())

ggsave("analysis/figures/gene_tree_error_f1.pdf", p,
       width = 9, height = 4.8, device = "pdf")
