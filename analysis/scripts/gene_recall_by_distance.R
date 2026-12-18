# Base-pair weighted recall of positive genes at the 5% FPR operating point,
# by relative distance change.
# RANGER-DTL score >= 0.6923; gdiff relaxed p_tail <= 0.024883.
# Run from the project root in RStudio.

library(dplyr)
library(tidyr)
library(ggplot2)

genes <- read.delim("analysis/data/gene_recall_5fpr.tsv") %>%
  mutate(gene_bp = as.numeric(gene_bp),
         gdiff_covered_bp = as.numeric(gdiff_covered_bp),
         ranger_tp_bp = ifelse(ranger_called == 1, gene_bp, 0),
         gdiff_tp_bp = ifelse(gdiff_coverage > 0.50, gene_bp, gdiff_covered_bp)) %>%
  mutate(bin = cut(rel_change_pct,
                   breaks = seq(0, 100, by = 10),
                   right = FALSE,
                   include.lowest = TRUE,
                   labels = paste0(seq(0, 90, by = 10), "-", seq(10, 100, by = 10))))

bins <- genes %>%
  group_by(bin) %>%
  summarise(n_genes = n(),
            pos_bp = sum(gene_bp),
            ranger_tp_bp = sum(ranger_tp_bp),
            gdiff_tp_bp = sum(gdiff_tp_bp),
            ranger_recall_bp = ranger_tp_bp / pos_bp,
            gdiff_recall_bp = gdiff_tp_bp / pos_bp,
            .groups = "drop")

write.table(bins, "analysis/data/gene_recall_5fpr_bins.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

plot_data <- bins %>%
  pivot_longer(cols = c(ranger_recall_bp, gdiff_recall_bp),
               names_to = "tool", values_to = "recall") %>%
  mutate(tool = factor(ifelse(tool == "gdiff_recall_bp", "gdiff", "RANGER-DTL"),
                       levels = c("RANGER-DTL", "gdiff")))

colors <- c("RANGER-DTL" = "black", "gdiff" = "#B2182B")

p <- ggplot(plot_data, aes(bin, recall, colour = tool, group = tool)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = colors, breaks = c("gdiff", "RANGER-DTL"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.2)) +
  coord_cartesian(ylim = c(0, 1.02)) +
  labs(x = "Distance change / species distance, |d_gene - d_species| / d_species (%)",
       y = "Recall of positive genes (base-pair weighted)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        panel.grid.minor = element_blank())

ggsave("analysis/figures/gene_recall_by_distance.pdf", p,
       width = 10, height = 4.8, device = "pdf")
