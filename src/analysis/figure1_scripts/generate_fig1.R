# Fig. 1 (A, B, C) assembled from the three panels:
# A on the left, B above C on the right. Run generate_fig1a.R and generate_fig1bc.R first.
#   cd <project_dir> && Rscript src/analysis/figure1_scripts/generate_fig1.R
suppressPackageStartupMessages({library(ggplot2); library(cowplot)})
o <- "data/analysis/crude_numbers/outputs/"
A <- readRDS(paste0(o, "fig1a_published_style.rds"))
BC <- readRDS(paste0(o, "fig1bc_published_style.rds"))
A <- A + theme(legend.text = element_text(size = 10, margin = margin(l = 4, r = 14)), legend.key.size = unit(0.45, "cm"),
               legend.margin = margin(-70, 0, 0, 0))   # pull the legend up towards the pie
right <- plot_grid(BC$B, BC$C, ncol = 1, rel_heights = c(1, 0.28), labels = c("B", "C"), label_fontface = "plain", align = "v", axis = "l")
fig <- plot_grid(A, right, nrow = 1, rel_widths = c(0.9, 1), labels = c("A", ""), label_fontface = "plain")
f <- paste0(o, "fig1_combined")
ggsave(paste0(f, ".pdf"), fig, width = 12, height = 5.6)
ggsave(paste0(f, ".png"), fig, width = 12, height = 5.6, dpi = 300)
svg(paste0(f, ".svg"), width = 12, height = 5.6); print(fig); invisible(dev.off())
