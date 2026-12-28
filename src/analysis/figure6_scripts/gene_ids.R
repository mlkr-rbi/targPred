# Fig. 6, step 2: HGNC symbol -> Ensembl gene ID table (genes_with_ensembl_ids.csv), read by GH_, ABC_ and cS2G_exploration.R.
# Replaces the live biomaRt query of the original GH_exploration.R (commented out there; the file it wrote was not kept).
# Source: the hg19 Ensembl gene annotation of the core pipeline (data/inputs/genes.hg19.ensembl.rds), the same
# annotation the GRB target genes come from. Symbols with several Ensembl IDs keep all of them, as biomaRt returns.
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/gene_ids.R
suppressPackageStartupMessages(library(GenomicRanges))
outputs <- "data/analysis/figure6/outputs"
dir.create(outputs, recursive = TRUE, showWarnings = FALSE)
g <- readRDS("data/inputs/genes.hg19.ensembl.rds")
genes <- unique(data.frame(hgnc_symbol = g$hgnc_symbol, ensembl_gene_id = names(g)))
genes <- genes[!is.na(genes$hgnc_symbol) & genes$hgnc_symbol != "", ]
write.csv(genes, file.path(outputs, "genes_with_ensembl_ids.csv"), row.names = FALSE)
message(nrow(genes), " symbol-ID pairs, ", length(unique(genes$hgnc_symbol)), " symbols")
