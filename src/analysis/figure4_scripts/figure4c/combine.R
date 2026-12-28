# Fig. 4C, step 3: combine array tasks into empirical p-values (p = (r + 1) / (N + 1), as in production), per null model x
# locus definition x study-trait set; BH within each null model x definition.
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4c/combine.R
suppressPackageStartupMessages({library(data.table)})
project_dir <- getwd()   # run from the project directory
W <- file.path(project_dir, "data/analysis/figure4/figure4c")   # inputs/, tasks/ and all outputs live here
setwd(W)
defs <- readRDS("loci_sets.rds")
fs <- list.files("tasks", pattern = "^task_\\d+\\.rds$", full.names = TRUE)
fs <- fs[!grepl("task_999", fs)]
tk <- lapply(fs, readRDS)
arms <- names(tk[[1]]$acc)
cat("tasks:", length(fs), "\nretried shuffles per null model:\n"); print(Reduce(`+`, lapply(tk, `[[`, "fail")))
psy_re <- "schizophrenia|autism|depress|bipolar|attention deficit|Tourette|obsessive|insomnia|anorexia|psychiatric|mental"
res <- list(); nulls <- list()
for (a in arms) for (d in names(defs)) {
  L <- lapply(tk, function(x) x$acc[[a]][[d]])
  n <- sum(sapply(L, `[[`, "n")); ge <- Reduce(`+`, lapply(L, `[[`, "ge"))
  s1 <- Reduce(`+`, lapply(L, `[[`, "s1")); s2 <- Reduce(`+`, lapply(L, `[[`, "s2")); mx <- do.call(pmax, lapply(L, `[[`, "mx"))
  s <- as.data.table(defs[[d]]$sets)
  m <- s1 / n; sd <- sqrt(pmax(s2 / n - m^2, 0) * n / (n - 1))
  s[, `:=`(null = a, def = d, n_shuf = n, null_mean = m, null_sd = sd, null_max = mx, fold = obs / m, z = (obs - m) / sd,
           p = (ge + 1) / (n + 1))]
  s[, p_BH := p.adjust(p, "BH")]
  s[, psychiatric := grepl(psy_re, trait, ignore.case = TRUE)]
  res[[paste(a, d)]] <- s
  nulls[[a]][[d]] <- list(sets = s[L[[1]]$keep], null = do.call(cbind, lapply(L, `[[`, "null")))
}
res <- rbindlist(res)
fwrite(res[, .(null, def, study, tid, trait, n_snps, n_loci, obs, n_shuf, null_mean, null_sd, null_max, fold, z, p, p_BH, psychiatric)],
       "all_sets_enrichment.csv")
saveRDS(nulls, "fig4c_studies_null.rds")
sm <- res[, .(sets = .N, pct_p05 = round(100 * mean(p < 0.05), 1), pct_BH05 = round(100 * mean(p_BH < 0.05), 1),
              median_fold = round(median(fold, na.rm = TRUE), 3), psy_sets = sum(psychiatric),
              psy_median_fold = round(median(fold[psychiatric], na.rm = TRUE), 3),
              other_median_fold = round(median(fold[!psychiatric], na.rm = TRUE), 3),
              psy_vs_other_p = signif(wilcox.test(fold[psychiatric], fold[!psychiatric])$p.value, 3)), by = .(null, def)]
fwrite(sm, "summary_by_null_and_definition.csv")
f4 <- res[study %in% c("GCST009600", "GCST90131901", "GCST012090", "GCST006803", "GCST007556") &
            grepl(psy_re, trait, ignore.case = TRUE)]
f4 <- f4[, .SD[1], by = .(null, def, study, n_loci)][, .(null, def, study, trait = ifelse(study == "GCST009600", "cross-disorder (5 traits)", trait),
         n_loci, obs, null_mean = round(null_mean, 1), null_max, fold = round(fold, 2), z = round(z, 1), p = signif(p, 3))]
fwrite(f4, "fig4c_studies.csv")
options(width = 200); print(sm); print(f4[def == "prod2023"])
