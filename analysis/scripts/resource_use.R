library(ggplot2)
library(dplyr)
library(patchwork)

source("analysis/scripts/resource_panels.R")

# ---- stacked CPU + memory ---------------------------------------------------
resource_combined <- (p_cpu / p_mem) &
  theme(legend.position = "none")

resource_combined

# ggsave("analysis/figures/resource_use.pdf", resource_combined,
#        width = 3.4, height = 8.0, device = "pdf")
# ggsave("analysis/figures/resource_memory.pdf", p_mem,
#        width = 3.4, height = 4.0, device = "pdf")
