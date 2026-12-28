# Fig. 1A in the layout of the published figure, from the corrected web table.
# Counts are those logged by crude_numbers_manuscript_plots.R for this run
# (data/processed/logs/crude_numbers.txt, "Inner/Middle/Outer ring" lines); the plot itself follows the
# production nested pie (same colours and ring order). The published panel was edited by hand after plotting
# (four-entry legend with renamed labels, three call-out labels); these edits are reproduced here.
#   cd <project_dir> && Rscript src/analysis/figure1_scripts/generate_fig1a.R
suppressPackageStartupMessages(library(ggplot2))
log <- readLines("data/processed/logs/crude_numbers.txt")
grab <- function(key) { l <- tail(grep(key, log, value = TRUE, fixed = TRUE), 1)
  as.numeric(sub(paste0(".*", key, ":? *([0-9]+).*"), "\\1", l)) }
n <- c(in_enh = grab("Inner ring in GRB:"), out_enh = grab("Inner ring out GRB:"),
       in_noov = grab("Inner ring in GRB - no ov:"), out_noov = grab("Inner ring out GRB - no ov:"),
       in_grb = grab("Middle ring in GRB:"), out_grb = grab("Middle ring out GRB:"),
       match = grab("GWAS and GRB match:"), novel = grab("Outer ring GRB novel:"),
       other = grab("Outer ring other:"), unknown = grab("Outer ring unknown:"))
print(n)
stopifnot(!anyNA(n), n["in_enh"] + n["in_noov"] == n["in_grb"], n["out_enh"] + n["out_noov"] == n["out_grb"],
          n["match"] + n["novel"] + n["unknown"] == n["in_grb"])

lv_in  <- rev(c("out GRB", "out GRB - no ov", "in GRB - no ov", "in GRB"))
inner  <- data.frame(subcat = factor(c("in GRB", "out GRB", "in GRB - no ov", "out GRB - no ov"), levels = lv_in),
                     value = n[c("in_enh", "out_enh", "in_noov", "out_noov")])
middle <- data.frame(subcat = factor(c("in GRB", "out GRB"), levels = c("in GRB", "out GRB")),
                     value = n[c("in_grb", "out_grb")])
outer  <- data.frame(subcat = factor(c("GWAS and GRB match", "GRB novel", "unknown", "other"),
                                     levels = c("GWAS and GRB match", "GRB novel", "unknown", "other")),
                     value = n[c("match", "novel", "unknown", "other")])
col_vec <- c("out GRB" = "#143159", "in GRB" = "#4E7DD9", "GRB novel" = "#D9A60D", "GWAS and GRB match" = "#DA3426",
             "in GRB - no ov" = "transparent", "out GRB - no ov" = "transparent", "other" = "transparent", "unknown" = "transparent")
tot <- sum(middle$value)
# call-outs (theta = y, clockwise from 12 o'clock; out-of-GRB segments start at 12 o'clock)
call <- data.frame(
  label = c("All GWAS loci", "GWAS loci with\ndetected enhancers", "Target gene\npredictions"),
  x0 = c(2.35, 1.2, 3.0), y0 = c(0.06, 0.33, 0.70) * tot,
  x1 = c(3.95, 4.0, 4.15), y1 = c(0.075, 0.30, 0.66) * tot)
plt <- ggplot() +
  geom_col(aes(x = 1, y = value, fill = subcat), data = inner, width = 0.9) +
  geom_col(aes(x = 2, y = value, fill = subcat), data = middle, width = 0.9) +   # small gap between rings, as in the old figure
  geom_col(aes(x = 3, y = value, fill = subcat), data = outer, width = 0.9) +
  geom_segment(aes(x = x0, y = y0, xend = x1, yend = y1), data = call, linewidth = 0.4) +
  geom_label(aes(x = x1, y = y1, label = label), data = call, size = 3.6, label.r = unit(0, "pt"),
             label.size = 0.4, lineheight = 0.9) +
  scale_x_continuous(limits = c(0, 4.2)) +
  scale_fill_manual(values = col_vec,
                    breaks = c("GRB novel", "GWAS and GRB match", "in GRB", "out GRB"),
                    labels = c("GRB novel", "GRB and GWAS match", "in GRB", "out of GRB")) +
  guides(fill = guide_legend(ncol = 2, byrow = FALSE)) +
  coord_polar(theta = "y", clip = "off") +
  theme_void(base_size = 15) +
  theme(legend.title = element_blank(), legend.position = "bottom",
        legend.key.size = unit(0.55, "cm"), plot.margin = margin(0, 0, 5, 0), legend.margin = margin(-30, 0, 0, 0))
out <- "data/analysis/crude_numbers/outputs/fig1a_published_style"
ggsave(paste0(out, ".pdf"), plt, width = 7, height = 7)
ggsave(paste0(out, ".png"), plt, width = 7, height = 7, dpi = 300)
svg(paste0(out, ".svg"), width = 7, height = 7); print(plt); invisible(dev.off())
saveRDS(plt, paste0(out, ".rds"))   # ggplot object, used by generate_fig1.R
