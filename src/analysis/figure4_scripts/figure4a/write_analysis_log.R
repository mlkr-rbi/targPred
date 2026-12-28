# Write analysis_log.txt for the LRR analysis (Fig. 4A). Same lines as wilcox_res_plots.R writes, but BH is run on
# the unique tests (one per trait) before trait names are joined to ontology IDs, and only traits with a p-value count as
# tested. Sections 1-2 compare with the production run and are written only when its tables are present
# (inputs/production_fig4a_traits.tsv, inputs/production_trait_info_with_categories.csv, copied from the production
# LRR_pheno outputs). Sections 3-4 use the outputs of lrr_wilcox.R.
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4a/write_analysis_log.R
suppressPackageStartupMessages(library(data.table))
B <- file.path(getwd(), "data/analysis/figure4/figure4a")
IN <- file.path(B, "inputs"); OUT <- file.path(B, "outputs")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
key <- function(x) { x <- tolower(trimws(x)); x <- gsub("['`’]", "_", x); x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("_+", "_", x); gsub("^_+|_+$", "", x) }
lg <- character(); add <- function(...) lg <<- c(lg, paste0(...))
cnt <- function(d, unit) {           # d: one row per trait, columns p, p_adj, longer
  add("  ", unit, " with at least one enhancer-gene pair whose enhancer is in a GRB: ", nrow(d))
  stopifnot(d[is.na(p), all(n_out_grb == 0)])
  add("  of these without pairs outside GRBs (no p-value): ", d[is.na(p), .N])
  add("  ", unit, " tested: ", d[!is.na(p), .N])
  s <- d[!is.na(p) & p_adj < 0.05]
  add("  Total significant ", unit, " (BH p < 0.05): ", nrow(s), " out of ", d[!is.na(p), .N], " (", round(100 * nrow(s) / d[!is.na(p), .N], 1), "%)")
  add("  Of these, number with median distance in GRB larger than out of GRB: ", s[longer == TRUE, .N])
}
add("LRR analysis log (corrected), written by figure4_scripts/figure4a/write_analysis_log.R on ", format(Sys.Date()))
add("Enhancer-gene distance inside vs outside GRBs, two-sided Wilcoxon rank-sum test per trait, BH-adjusted.")
pf <- file.path(IN, "production_fig4a_traits.tsv"); pif <- file.path(IN, "production_trait_info_with_categories.csv")
if (file.exists(pf) && file.exists(pif)) {
add("Original log: production LRR_pheno/outputs/analysis_log.txt (unchanged)."); add("")
P <- fread(pf); pti <- fread(pif)
P[, k := key(trait)]; pti[, k := key(MAPPED_TRAIT)]
P[, `:=`(p = wilcox_p_in_vs_out, longer = median_pair_dist_in_grb > median_pair_dist_out_grb)]; stopifnot(!anyDuplicated(P$trait))
j <- merge(P, pti[, .(k, MAPPED_TRAIT, EFO_ID, category)], by = "k", all.x = TRUE, allow.cartesian = TRUE); j[, b := p.adjust(p, "BH")]
P[, p_adj := p.adjust(p, "BH")]
dup <- j[, .N, by = trait][N > 1]
add("1. Production run, published order (trait names joined to ontology IDs first, then BH)")
add("  Total significant traits: ", j[b < 0.05, .N], " out of ", nrow(j), " rows")
add("  Of these, number with median distance in GRB larger than out of GRB: ", j[b < 0.05 & longer == TRUE, .N])
add("  Rows are not unique traits: ", nrow(dup), " of ", nrow(P), " tests match more than one ontology ID and are counted ", "more than once:")
for (t in dup$trait) add("    ", t, " -> ", paste(j[trait == t, EFO_ID], collapse = ", "))
add(""); add("2. Production run, corrected (BH on unique tests, before the join; all trait categories, not only diseases)")
cnt(P, "traits")
m <- merge(unique(j[, .(trait, b)]), P[, .(trait, p_adj)], by = "trait")
add("  Traits whose significance call changes: ", m[(b < 0.05) != (p_adj < 0.05), .N])
add("")
} else add("Production tables not found in ", IN, ": sections 1-2 skipped.", "\n")
for (ps in c("all", "p001")) {
  r <- fread(file.path(OUT, paste0("traits_", ps, ".tsv")))
  stopifnot(!anyDuplicated(r$MAPPED_TRAIT)); r[, `:=`(p = wilcox_p_in_vs_out, longer = med_in_larger)]
  r[, p_adj := p.adjust(p, "BH")]
  add(if (ps == "all") "3. Full trait set, published locus setting (r2 0.6 / 500 kb), all enhancer-gene pairs (no empP filter)" else
      "4. Full trait set, published locus setting, pairs with empP < 0.001 (sensitivity analysis)")
  add("  All trait categories:"); cnt(r, "traits"); add("  Disease traits (BH across all categories):"); cnt(r[category == "DISEASE"], "disease traits"); add("")
}
writeLines(lg, file.path(OUT, "analysis_log.txt")); cat(lg, sep = "\n")
