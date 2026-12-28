# Fig. 4A, step 2: per-trait Wilcoxon test of enhancer-gene distance for pairs whose
# enhancer is inside vs outside a GRB.
#
# Reproduces, for the observed GRBs only, the production overlapping_snps_enh_perTrait.R
# + grb_shuffle_per_trait-2.R (test_pair_dist_in_vs_out_grb) + the counting in wilcox_res_plots.R:
#   - per trait, every distinct (SNPS, LDblock, MAPPED_TRAIT) row whose LD block overlaps an
#     enhancer contributes all empP pairs of that enhancer (chr1-22), duplicates kept;
#   - enhancer "in GRB" = enhancer range overlaps a GRB (type "any");
#   - distance = |transcript_position - floor((enh_start + enh_end) / 2)|;
#   - traits without any in-GRB pair are skipped; two-sided wilcox.test(in, out);
#   - BH over all tested traits, then counted among DISEASE traits.
# The 10,000 GRB shuffles of grb_shuffle_per_trait-2.R are not run: they feed empirical p-values
# that are not used in Fig. 4A.
# Instead of expanding rows, each pair carries a weight (number of the trait's SNP rows hitting
# its enhancer). The rank-sum test is computed from these weights with the same normal
# approximation, tie and continuity correction as wilcox.test; when both groups have < 50
# values, the expanded vectors are passed to wilcox.test itself (exact test as in R).
#
# Two pair sets:  all  = every empP pair (as in the code; no empP filter is applied there)
#                 p001 = pairs with empP < 0.001 (sensitivity only; not used for Fig. 4A)
# Needs trait_info_with_categories.csv from trait_categories.R.
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4a/lrr_wilcox.R
suppressPackageStartupMessages({library(data.table); library(GenomicRanges); library(stringr)})
project_dir <- getwd()
OUT <- file.path(project_dir, "data/analysis/figure4/figure4a/outputs")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
st <- "published"   # locus setting label kept in the output tables

# ---- shared inputs: empP pairs, enhancer GRB status ------------------------------------------
pairs_fn <- file.path(OUT, "empP_pairs.rds")   # cache, rebuilt when deleted
if (!file.exists(pairs_fn)) {
  pp <- rbindlist(lapply(paste0("chr", 1:22), function(chr) {
    fread(file.path(project_dir, "data/processed/empP", paste0("empP_CAGEenhPermissive_hg19Ens_6.4Mb_", chr, ".txt")),
          select = c("enh_pos", "transcript_position", "empP_median_twoTailed"))
  }))
  sp <- str_split_fixed(pp$enh_pos, ":|-|_", 3)
  pp[, `:=`(enh_chr = sp[, 1], enh_start = as.numeric(sp[, 2]), enh_end = as.numeric(sp[, 3]))]
  pp[, dist := abs(as.numeric(transcript_position) - floor((enh_start + enh_end) / 2))]
  enh <- unique(pp[, .(enh_pos, enh_chr, enh_start, enh_end)])
  grbs <- readRDS(file.path(project_dir, "data/processed/GRBs_with_targets.gr.rds"))
  enh_gr <- GRanges(enh$enh_chr, IRanges(enh$enh_start, enh$enh_end))
  enh[, enh_in_grb := overlapsAny(enh_gr, grbs)]
  enh[, enh_id := .I]
  pp <- enh[, .(enh_pos, enh_id, enh_in_grb)][pp, on = "enh_pos"]
  pp <- pp[, .(enh_id, enh_in_grb, dist, empP = empP_median_twoTailed)]
  saveRDS(list(pairs = pp, enh = enh), pairs_fn)
}
sh <- readRDS(pairs_fn); pp <- sh$pairs; enh <- sh$enh
enh_gr <- GRanges(enh$enh_chr, IRanges(enh$enh_start, enh$enh_end))

trait_info <- fread(file.path(OUT, "trait_info_with_categories.csv"))
traits_run <- unique(trait_info$MAPPED_TRAIT)   # the per-trait script ran on all trait_info traits (incl. NA category)

# ---- trait rows x enhancer hits ----------------------------------------------------
gw <- unique(fread(file.path(project_dir, "data/outputs/gwas_associations.csv"),
                   select = c("SNPS", "LDblock", "MAPPED_TRAIT")))
gw <- gw[MAPPED_TRAIT %in% traits_run & !is.na(LDblock) & LDblock != ""]
sp <- str_split_fixed(gw$LDblock, ":|-|_", 3)
chr <- sp[, 1]; chr[chr %in% c("23", "chr23")] <- "chrX"
loc_gr <- GRanges(chr, IRanges(as.numeric(sp[, 2]), as.numeric(sp[, 3])))
h <- findOverlaps(loc_gr, enh_gr)
hits <- data.table(MAPPED_TRAIT = gw$MAPPED_TRAIT[queryHits(h)], enh_id = subjectHits(h))
w <- hits[, .(w = .N), by = .(MAPPED_TRAIT, enh_id)]            # SNP rows of the trait hitting enhancer
message(st, ": ", nrow(gw), " SNP-trait rows, ", nrow(w), " trait-enhancer hits")

# weighted two-sample rank-sum test, as wilcox.test(x, y) (two-sided, correct = TRUE)
wtest <- function(d, cx, cy) {
  cx <- as.numeric(cx); cy <- as.numeric(cy)          # integer nx*ny overflows for large traits
  nx <- sum(cx); ny <- sum(cy)
  if (nx == 0 || ny == 0) return(NA_real_)
  if (nx < 50 && ny < 50) return(suppressWarnings(wilcox.test(rep(d, cx), rep(d, cy))$p.value))
  t <- cx + cy; o <- order(d); d <- d[o]; cx <- cx[o]; t <- t[o]
  rk <- cumsum(t) - (t - 1) / 2
  W <- sum(cx * rk) - nx * (nx + 1) / 2
  z <- W - nx * ny / 2
  sig <- sqrt((nx * ny / 12) * ((nx + ny + 1) - sum(t^3 - t) / ((nx + ny) * (nx + ny - 1))))
  z <- (z - sign(z) * 0.5) / sig
  2 * min(pnorm(z), pnorm(z, lower.tail = FALSE))
}
wmedian <- function(d, cnt) {         # median(rep(d, cnt))
  n <- sum(cnt); if (n == 0) return(NA_real_)
  o <- order(d); d <- d[o]; cs <- cumsum(cnt[o])
  lo <- d[which(cs >= (n + 1) %/% 2)[1]]; hi <- d[which(cs >= n %/% 2 + 1)[1]]
  (lo + hi) / 2
}

run_set <- function(pairs, label) {
  traits <- unique(w$MAPPED_TRAIT)
  chunks <- split(traits, ceiling(seq_along(traits) / 300))
  res <- rbindlist(lapply(chunks, function(tr) {
    x <- pairs[w[MAPPED_TRAIT %in% tr], on = "enh_id", allow.cartesian = TRUE, nomatch = NULL]
    agg <- x[, .(cx = sum(w[enh_in_grb]), cy = sum(w[!enh_in_grb])), by = .(MAPPED_TRAIT, dist)]
    agg[, .(n_in_grb = sum(cx), n_out_grb = sum(cy),
            median_pair_dist_in_grb = wmedian(dist, cx), median_pair_dist_out_grb = wmedian(dist, cy),
            wilcox_p_in_vs_out = wtest(dist, cx, cy)), by = MAPPED_TRAIT]
  }))
  res <- res[n_in_grb > 0]                                       # "Skipping trait with no enhancers in GRBs"
  res[, pair_set := label]
  res
}
res <- rbind(run_set(pp, "all"), run_set(pp[!is.na(empP) & empP < 0.001], "p001"))
res[, setting := st]
fwrite(res, file.path(OUT, "in_vs_out_grb_median_test.tsv"), sep = "\t")

# ---- counting: BH over the unique tests (one per trait), THEN join to trait_info -------------------
# wilcox_res_plots.R joined first (by normalised name), so 16 traits entered BH and the counts twice.
cat_tab <- trait_info[, .(MAPPED_TRAIT, EFO_ID, category)]
stopifnot(!anyDuplicated(cat_tab$MAPPED_TRAIT))
summ <- rbindlist(lapply(c("all", "p001"), function(ps) {
  r <- res[pair_set == ps]; stopifnot(!anyDuplicated(r$MAPPED_TRAIT))
  r[, p_adj := p.adjust(wilcox_p_in_vs_out, method = "BH")]
  r <- merge(r, cat_tab, by = "MAPPED_TRAIT")
  r[, med_in_larger := median_pair_dist_in_grb > median_pair_dist_out_grb]
  fwrite(r, file.path(OUT, paste0("traits_", ps, ".tsv")), sep = "\t")
  d <- unique(r[category == "DISEASE"], by = "MAPPED_TRAIT")
  data.table(setting = st, pair_set = ps,
             traits_tested = uniqueN(r$MAPPED_TRAIT),
             sig_all = uniqueN(r[p_adj < 0.05, MAPPED_TRAIT]),
             disease_tested = nrow(d),
             disease_sig = d[p_adj < 0.05, .N],
             disease_sig_in_larger = d[p_adj < 0.05 & med_in_larger == TRUE, .N],
             disease_sig_out_larger = d[p_adj < 0.05 & med_in_larger == FALSE, .N])
}))
fwrite(summ, file.path(OUT, "summary.tsv"), sep = "\t")
print(summ)
