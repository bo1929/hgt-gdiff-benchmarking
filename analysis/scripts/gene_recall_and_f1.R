library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

colors <- c("RANGER-DTL" = "black", "gdiff" = "#B2182B")
theme_ga <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        panel.grid.minor = element_blank())

recall_bins <- read.delim("analysis/data/gene_recall_5fpr_bins.tsv") %>%
  mutate(bin = factor(bin, levels = bin))
f1_bins <- read.delim("analysis/data/gene_tree_error_f1_bins.tsv") %>%
  mutate(bin = factor(bin, levels = bin))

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
  geom_point(size = 2.2) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.2)) +
  coord_cartesian(ylim = c(0, 1.02)) +
  labs(x = "Gene tree to species tree change (%)",
       y = "Recall (bp)") +
  theme_ga +
  theme(axis.text.x = element_text(angle = 30, hjust=1))

p_f1 <- ggplot(f1_data, aes(bin, f1, colour = tool, group = tool)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 0.4, 0.1)) +
  coord_cartesian(ylim = c(0, 0.4)) +
  labs(x = "Gene tree estimation error (nRF)",
       y = "F1 (bp)") +
  theme_ga +
  theme(axis.text.x = element_text(angle = 30, hjust=1))

combined <- (p_recall / p_f1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
combined

ggsave("analysis/figures/gene_recall_and_f1.pdf", combined, width = 10, height = 9.6, device = "pdf")
