# Fig. 4C, step 2 (SLURM array task, run.slurm): shuffle the GRBs n times per null model and, for every locus definition and
# study-trait set, count loci overlapping the shuffled GRBs. Keeps running summaries (n >= observed, sum, sum of
# squares, max) for all sets, and the full null vector for the published Fig 4C studies.
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4c/shuffle_task.R <task_id> <n_per_task>
# Needs bedtools (v2.30.0 for the published re-run; set BEDTOOLS if it is not on PATH) and, in
# data/analysis/figure4/figure4c/inputs/: grb_with_targets.bed, hg19.chrom.sizes.noY, hg19_gaps.bed.
# Null models (bedtools shuffle -i GRBs -g hg19 without chrY, -noOverlapping in all):
#   baseline     as production (no exclusions; chromosomes chosen at random)
#   gaps         excluding hg19 assembly gaps (centromeres, telomeres, heterochromatin, contig/clone gaps)
#   gaps_chrom   excluding gaps and keeping each GRB on its own chromosome
# Excluding the original GRB positions (as Methods 4.8 states) is not feasible: placing 991 Mb of non-overlapping
# GRBs outside the 991 Mb they occupy did not finish (bedtools ran > 9 min on one shuffle), so it is not tested.
suppressPackageStartupMessages({library(GenomicRanges); library(data.table)})
a <- commandArgs(TRUE); task <- as.integer(a[1]); n <- as.integer(a[2])
project_dir <- getwd()   # run from the project directory
W <- file.path(project_dir, "data/analysis/figure4/figure4c")   # inputs/, tasks/ and all outputs live here
setwd(W)
bt <- Sys.getenv("BEDTOOLS", "bedtools")
base <- paste(bt, "shuffle -i inputs/grb_with_targets.bed -g inputs/hg19.chrom.sizes.noY -noOverlapping -maxTries 10000")
arms <- c(baseline = "", gaps = "-excl inputs/hg19_gaps.bed", gaps_chrom = "-excl inputs/hg19_gaps.bed -chrom")
fig4c <- c("GCST009600", "GCST90131901", "GCST012090", "GCST006803", "GCST007556")
defs <- readRDS("loci_sets.rds")
init <- function(d) { k <- nrow(d$sets); list(ge = integer(k), s1 = numeric(k), s2 = numeric(k), mx = integer(k), n = 0L,
  keep = which(d$sets$study %in% fig4c), null = NULL) }
acc <- setNames(lapply(names(arms), function(x) lapply(defs, init)), names(arms))
fail <- setNames(integer(length(arms)), names(arms))
for (i in seq_len(n)) {
  sh <- (task - 1L) * n + i
  for (ai in seq_along(arms)) {
    # bedtools occasionally cannot place one GRB (it then drops it): retry with a new seed (rejection sampling)
    for (try in 0:19) {
      seed <- ai * 1e6 + sh + try * 1e7
      out <- suppressWarnings(system(paste(base, arms[ai], "-seed", sprintf("%.0f", seed), "2>/dev/null"), intern = TRUE))
      if (is.null(attr(out, "status")) && length(out) == 1420) break
      fail[ai] <- fail[ai] + 1L
    }
    if (length(out) != 1420) next
    x <- tstrsplit(out, "\t")
    sg <- GRanges(x[[1]], IRanges(as.integer(x[[2]]) + 1L, as.integer(x[[3]])))
    for (d in names(defs)) {
      g <- defs[[d]]; A <- acc[[ai]][[d]]
      cnt <- tabulate(g$gr$set[overlapsAny(g$gr, sg)], nbins = nrow(g$sets))
      A$ge <- A$ge + (cnt >= g$sets$obs); A$s1 <- A$s1 + cnt; A$s2 <- A$s2 + cnt^2; A$mx <- pmax(A$mx, cnt); A$n <- A$n + 1L
      A$null <- cbind(A$null, cnt[A$keep])
      acc[[ai]][[d]] <- A
    }
  }
}
dir.create("tasks", showWarnings = FALSE)
saveRDS(list(acc = acc, fail = fail), sprintf("tasks/task_%03d.rds", task))
cat("task", task, "done; retried shuffles per arm:", paste(names(fail), fail, collapse = ", "), "\n")
