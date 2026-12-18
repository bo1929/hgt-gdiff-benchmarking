# Shared N=64 CPU and memory panels for resource_use.R and Figure3-mid.R

theme_res <- theme_bw(base_size = 11.5) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        plot.margin = margin(4, 4, 4, 4))

# ---- mean CPU time per N=64 replicate (RANGER total; gdiff all pairs) ----
cpu <- read.delim("analysis/data/resource_use_n64_allpairs.tsv")
cpu$method <- factor(cpu$method, levels = c("RANGER-DTL", "gdiff"))
cpu_tot <- cpu %>%
  group_by(method) %>%
  summarise(cpu_h = sum(cpu_h_mean), .groups = "drop") %>%
  mutate(x = as.numeric(method),
         label = c("18.9 h\n(5.4 h IQ-TREE)",
                   "11.5 min\n(sketch + detect)")[x])
cpu_cols <- c("RANGER-DTL" = "black", "gdiff" = "#B2182B")

p_cpu <- ggplot(cpu_tot, aes(x, cpu_h, colour = method)) +
  geom_point(size = 4.8, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.6, size = 2.5, lineheight = 0.9,
            colour = "black", show.legend = FALSE) +
  scale_colour_manual(values = cpu_cols) +
  scale_x_continuous(breaks = 1:2, labels = c("RANGER-DTL", "gdiff"), limits = c(0.5, 2.5)) +
  scale_y_log10(breaks = c(1/60, 1/6, 1, 10), labels = c("1 m", "10 m", "1 h", "10 h"),
                limits = c(0.01, 80), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Mean CPU time") +
  theme_res +
  labs(subtitle = "N=64") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

# ---- mean peak memory use ---------------------------------------------------
mem <- read.delim("analysis/data/resource_memory_n64.tsv")
mem$method <- factor(mem$method, levels = c("RANGER-DTL", "gdiff"))
mem$x <- as.numeric(mem$method)

p_mem <- ggplot(mem, aes(x, mean_rss_mb, colour = method)) +
  geom_point(size = 4.8, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f", mean_rss_mb)),
            vjust = -1.1, size = 3.1, colour = "black", show.legend = FALSE) +
  scale_colour_manual(values = cpu_cols) +
  scale_x_continuous(breaks = 1:2, labels = c("RANGER-DTL", "gdiff"), limits = c(0.5, 2.5)) +
  scale_y_continuous(limits = c(0, 80), breaks = c(0, 20, 40, 60, 80),
                     expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "Mean peak memory (MB)") +
  theme_res +
  theme(axis.text.x = element_text(size = 10, angle = 15, hjust = 1))
