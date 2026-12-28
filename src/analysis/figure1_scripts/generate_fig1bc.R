# Fig. 1B and 1C in the layout of the published figure.
# Data preparation copied from crude_numbers_manuscript_plots.R (enhtrans_sub: unique transcript x bin rows with
# cm_enh_num_4gene > 0, transcripts with zero promoter CAGE signal removed); one-sided Wilcoxon (bystander < target)
# per bin as in production. Published panel edits reproduced: 1-10^3 bin dropped, bins titled by upper bound,
# legend inside, '*' bracket where p < 0.05, n per box moved to the 1C table.
#   cd <project_dir> && Rscript src/analysis/figure1_scripts/generate_fig1bc.R [out_prefix]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(cowplot)})
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "data/analysis/crude_numbers/outputs/fig1bc_published_style"
et <- read.csv("data/analysis/crude_numbers/outputs/loci_EP.csv")
prom <- readRDS("data/inputs/promoter_cage_tpm_df_fixed_pooled.rds")
null_prom <- sapply(strsplit(rownames(prom[rowSums(prom) == 0, ]), ":"), `[`, 2)
d <- et %>% select(ensembl, symbol, transcript, ranges_binned, target_gene, cm_enh_num_4gene) %>% unique() %>%
  filter(!is.na(ranges_binned), cm_enh_num_4gene > 0, !(transcript %in% null_prom))

bins <- c("10^3-10^4" = '""<10^4', "10^4-10^5" = '""<10^5', "10^5-10^6" = '""<10^6', "10^6-" = '""<6.5%*%10^6')
d <- d %>% filter(ranges_binned %in% names(bins)) %>%
  mutate(bin = factor(bins[ranges_binned], levels = bins), target_gene = factor(target_gene, levels = c("No", "Yes")))
st <- d %>% group_by(bin) %>% summarise(
  p = wilcox.test(cm_enh_num_4gene[target_gene == "No"], cm_enh_num_4gene[target_gene == "Yes"], alternative = "less")$p.value,
  top = max(boxplot.stats(cm_enh_num_4gene[target_gene == "No"])$stats[5], boxplot.stats(cm_enh_num_4gene[target_gene == "Yes"])$stats[5]),
  .groups = "drop") %>% mutate(y = top + 1.5, star = ifelse(p < 0.05, "*", ""))
n <- d %>% count(bin, target_gene)
print(st); print(tidyr::pivot_wider(n, names_from = bin, values_from = n))
write.csv(merge(st[, c("bin", "p")], tidyr::pivot_wider(n, names_from = target_gene, values_from = n)), paste0(out, ".csv"), row.names = FALSE)

pal <- c(No = "#D9A60D", Yes = "#4E7DD9")
sig <- st %>% filter(star != "")
pB <- ggplot(d, aes(target_gene, cm_enh_num_4gene, fill = target_gene)) +
  geom_boxplot(outlier.shape = NA, width = 0.75) +
  geom_segment(data = sig, aes(x = 1, xend = 2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = sig, aes(x = 1.5, y = y + 0.4, label = star), inherit.aes = FALSE, size = 5) +
  facet_wrap(~bin, nrow = 1, labeller = label_parsed) +
  coord_cartesian(ylim = c(0, 30)) +
  scale_fill_manual(values = pal, name = "Target gene") +
  labs(x = NULL, y = "Number of enhancers") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), panel.spacing.x = unit(0.6, "lines"), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 7), strip.text = element_text(size = 9),
        legend.position = "inside", legend.position.inside = c(0.12, 0.8), legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 8), legend.title = element_text(size = 10))
# 1C: table of transcripts per bin, row names in the first column as in the published panel
tab <- n %>% mutate(row = factor(ifelse(target_gene == "Yes", "Target gene", "Bystander gene"),
                                 levels = c("Target gene", "Bystander gene")), x = as.integer(bin) + 0.5, w = 1, lab = as.character(n))
tab <- rbind(tab, tab %>% distinct(target_gene, row) %>%
               mutate(bin = NA, n = NA, x = 0.5, w = 1, lab = as.character(row)) %>% select(names(tab)))
pC <- ggplot(tab, aes(x, row, fill = target_gene)) +
  geom_tile(aes(width = w), colour = "black", linewidth = 0.4, alpha = 0.85) + geom_text(aes(label = lab), size = 3.2) +
  annotate("text", x = seq_along(bins) + 0.5, y = 2.58, label = bins, parse = TRUE, size = 3.2, hjust = 0.5, vjust = 0) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_continuous(limits = c(0, length(bins) + 1), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 1.3))) +
  theme_void(base_size = 10) + theme(plot.margin = margin(4, 8, 0, 5))
fig <- plot_grid(pB, pC, ncol = 1, rel_heights = c(1, 0.28), labels = c("B", "C"), align = "v", axis = "l")
ggsave(paste0(out, ".pdf"), fig, width = 6, height = 4.6)
ggsave(paste0(out, ".png"), fig, width = 6, height = 4.6, dpi = 300)
svg(paste0(out, ".svg"), width = 6, height = 4.6); print(fig); invisible(dev.off())
saveRDS(list(B = pB, C = pC), paste0(out, ".rds"))   # ggplot objects, used by generate_fig1.R
