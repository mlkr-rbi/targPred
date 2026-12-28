# Fig. 4C, step 1: locus sets per study-trait (>= 30 SNPs) for each locus definition, merged within a set (reduce(), as in
# the production Fig 4C scripts), and the observed number of loci overlapping the real GRBs.
# Definitions:
#   prod2023     LDblock from the November 2023 GWAS file used for the published Fig 4C null
#                (inputs/gwas_associations_LD_processed.csv); used for the figure
#   current      LDblock from the current core GWAS table (data/outputs/gwas_associations.csv)
# Inputs in data/analysis/figure4/figure4c/inputs/: gwas_associations_LD_processed.csv, grb_with_targets.bed
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4c/prep_loci.R
suppressPackageStartupMessages({library(GenomicRanges); library(data.table)})
project_dir <- getwd()   # run from the project directory
W <- file.path(project_dir, "data/analysis/figure4/figure4c")   # inputs/, tasks/ and all outputs live here
setwd(W)
cols <- c("SNPS", "LDblock", "STUDY.ACCESSION", "MAPPED_TRAIT_ID", "MAPPED_TRAIT")
gw23 <- fread("inputs/gwas_associations_LD_processed.csv", select = cols)
gwcur <- fread(file.path(project_dir, "data/outputs/gwas_associations.csv"), select = cols)
b <- fread("inputs/grb_with_targets.bed", header = FALSE)
grb <- GRanges(b$V1, IRanges(b$V2 + 1, b$V3))

build <- function(chr, start, end, study, tid, trait, snp) {
  d <- data.table(chr, start, end, study, tid, trait, snp)[!is.na(start) & !is.na(end) & tid != ""]
  d[, key := paste(study, tid, sep = "|")]
  ns <- d[, .(n_snps = uniqueN(snp), trait = trait[1]), by = .(key, study, tid)][n_snps >= 30]
  d <- d[key %in% ns$key]
  gl <- reduce(split(GRanges(d$chr, IRanges(d$start, d$end)), d$key))
  ns <- ns[match(names(gl), key)]
  ns[, set := seq_len(.N)]
  gr <- unlist(gl, use.names = FALSE); gr$set <- rep(ns$set, lengths(gl))
  ns[, n_loci := lengths(gl)]
  ns[, obs := tabulate(gr$set[overlapsAny(gr, grb)], nbins = .N)]
  list(gr = gr, sets = as.data.frame(ns))
}

from_ldblock <- function(g) {
  g <- g[!is.na(LDblock) & LDblock != ""]
  p <- tstrsplit(g$LDblock, ":|-|_"); chr <- p[[1]]; chr[chr %in% c("23", "chr23")] <- "chrX"
  build(chr, as.numeric(p[[2]]), as.numeric(p[[3]]), g$STUDY.ACCESSION, g$MAPPED_TRAIT_ID, g$MAPPED_TRAIT, g$SNPS)
}
defs <- list(prod2023 = from_ldblock(gw23), current = from_ldblock(gwcur))
for (n in names(defs)) cat(sprintf("%-14s sets %5d  loci %7d  median loci/set %4.0f  frac in GRB %.3f\n", n, nrow(defs[[n]]$sets),
  length(defs[[n]]$gr), median(defs[[n]]$sets$n_loci), sum(defs[[n]]$sets$obs) / sum(defs[[n]]$sets$n_loci)))
saveRDS(defs, "loci_sets.rds")
