# Fig. 4C, step 4: redrawn with the re-run null (10,000 GRB shuffles; main null: assembly gaps excluded, GRBs kept on their
# chromosome), on the published locus set (prod2023). Same four studies and layout as the published panel:
# null density per study, observed number of loci in GRBs as a red dashed line; p (and BH across all 2,197
# study-traits) and fold enrichment added per panel. Supplementary version overlays the three null models.
# Outputs in data/analysis/figure4/figure4c/ (fig4c_final.* is the panel).
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4c/generate_fig4c.R
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
project_dir <- getwd()   # run from the project directory
W <- file.path(project_dir, "data/analysis/figure4/figure4c")   # inputs/, tasks/ and all outputs live here
setwd(W)
nulls <- readRDS("fig4c_studies_null.rds")
res <- fread("all_sets_enrichment.csv")
show <- data.table(study = c("GCST006803", "GCST007556", "GCST012090", "GCST009600"),
                   tid = c("MONDO_0005090", "EFO_0003756", "MONDO_0002009", "MONDO_0005090"),
                   title = c("schizophrenia", "autism spectrum\ndisorder", "major depressive\ndisorder", "8 psychiatric\ndisorders"))
show[, title := factor(title, levels = title)]
get_null <- function(arm) rbindlist(lapply(seq_len(nrow(show)), function(i) {
  x <- nulls[[arm]]$prod2023; k <- which(x$sets$study == show$study[i] & x$sets$tid == show$tid[i])
  data.table(title = show$title[i], count = x$null[k, ], null = arm) }))
nd <- rbindlist(lapply(c("baseline", "gaps", "gaps_chrom"), get_null))
st <- merge(show, res[def == "prod2023"], by = c("study", "tid"))
fmt <- function(p) ifelse(p < 1e-3, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3)))
lab <- st[null == "gaps_chrom", .(title, obs, label = paste0(fmt(p), "\nBH ", sub("^p ", "", fmt(p_BH)), "\nfold ", sprintf("%.2f", fold)))]
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), panel.border = element_rect(fill = NA, colour = "grey60"),
  strip.text = element_text(face = "bold", size = 9), axis.title = element_text(face = "bold"))

main <- ggplot(nd[null == "gaps_chrom"], aes(count)) +
  geom_density(bw = 1.5, linewidth = 0.7) +
  geom_vline(data = lab, aes(xintercept = obs), colour = "#DA3426", linetype = "dashed", linewidth = 0.7) +
  facet_wrap(~title, nrow = 1, scales = "free") +   # as published: curve + observed line only; p-values in Supp. table 2
  labs(x = "Number of loci", y = "Distribution") + th + theme(axis.text.y = element_text(size = 6))
out <- "fig4c_gaps_chrom"
ggsave(paste0(out, ".pdf"), main, width = 7.5, height = 2.3)
ggsave(paste0(out, ".png"), main, width = 7.5, height = 2.3, dpi = 300)
svg(paste0(out, ".svg"), width = 7.5, height = 2.3); print(main); invisible(dev.off())

pal <- c(baseline = "grey55", gaps = "#4E7DD9", gaps_chrom = "black")
nd[, null := factor(null, levels = names(pal), labels = c("original (no exclusions)", "gaps excluded", "gaps excluded, same chromosome"))]
names(pal) <- levels(nd$null)
supp <- ggplot(nd, aes(count, colour = null)) +
  geom_density(bw = 1.5, linewidth = 0.6, key_glyph = "path") +
  geom_vline(data = lab, aes(xintercept = obs), colour = "#DA3426", linetype = "dashed", linewidth = 0.6) +
  facet_wrap(~title, nrow = 1, scales = "free") + scale_colour_manual(values = pal, name = "Null model") +
  scale_y_continuous(labels = NULL) + labs(x = "Number of loci", y = "Distribution") + th + theme(legend.position = "bottom")
ggsave("fig4c_null_models_supp.pdf", supp, width = 7.5, height = 2.9)
ggsave("fig4c_null_models_supp.png", supp, width = 7.5, height = 2.9, dpi = 300)
fwrite(st[, .(study, trait = title, null, n_loci, obs, null_mean = round(null_mean, 1), null_max, fold = round(fold, 2),
              z = round(z, 1), p = signif(p, 3), p_BH = signif(p_BH, 3))][order(null, study)], "fig4c_redraw_values.csv")
print(lab)

# Bare panels in the style of the published composite (LRR_Panel_plot_v7.png): one plot per study, no titles or
# axis titles (added in the composite), thin black density, thin red dashed observed line, faint grid, white panel.
suppressPackageStartupMessages(library(cowplot))
bare_th <- theme_minimal(base_size = 7) + theme(axis.title = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
  panel.grid.minor = element_line(colour = "grey96", linewidth = 0.2), panel.background = element_rect(fill = "white", colour = NA),
  plot.background = element_rect(fill = "white", colour = NA), axis.text = element_text(size = 5.5, colour = "grey30"),
  plot.margin = margin(4, 4, 4, 4))
fname <- c("schizophrenia", "autism", "mdd", "cross_disorder")
bare <- lapply(seq_len(nrow(show)), function(i) {
  t <- show$title[i]
  p <- ggplot(nd[null == "gaps excluded, same chromosome" & title == t], aes(count)) +
    geom_density(bw = 1.5, linewidth = 0.45) +
    geom_vline(xintercept = lab[title == t]$obs, colour = "red", linetype = "dashed", linewidth = 0.45) + bare_th
  ggsave(sprintf("fig4c_panel_%s.pdf", fname[i]), p, width = 1.9, height = 1.9)
  ggsave(sprintf("fig4c_panel_%s.png", fname[i]), p, width = 1.9, height = 1.9, dpi = 600)
  p })
row <- plot_grid(plotlist = bare, nrow = 1)
ggsave("fig4c_panels_bare_row.pdf", row, width = 7.6, height = 1.9)
ggsave("fig4c_panels_bare_row.png", row, width = 7.6, height = 1.9, dpi = 600)

# Complete panel C as in the manuscript: bare panels + study titles, shared axis titles and the letter C.
titled <- lapply(seq_along(bare), function(i) bare[[i]] + ggtitle(as.character(show$title[i])) +
  theme(plot.title = element_text(face = "bold", size = 7.5, hjust = 0.5, lineheight = 0.95)))
grid4 <- plot_grid(plotlist = titled, nrow = 1, align = "h") + theme(plot.background = element_rect(fill = "white", colour = NA))
full <- plot_grid(
  plot_grid(ggdraw() + draw_label("Distribution", angle = 90, fontface = "bold", size = 9), grid4, nrow = 1, rel_widths = c(0.035, 1)),
  ggdraw() + draw_label("Number of loci", fontface = "bold", size = 9), ncol = 1, rel_heights = c(1, 0.09))
nob <- theme(plot.background = element_rect(fill = "white", colour = NA))   # no outline from the nested grids
full <- ggdraw() + draw_plot(full + nob, x = 0.03, width = 0.97) + draw_label("C", x = 0.012, y = 0.97, hjust = 0, vjust = 1, size = 14) + nob
ggsave("fig4c_final.pdf", full, width = 7.6, height = 2.3)
ggsave("fig4c_final.png", full, width = 7.6, height = 2.3, dpi = 600)
svg("fig4c_final.svg", width = 7.6, height = 2.3); print(full); invisible(dev.off())
