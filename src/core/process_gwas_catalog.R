# Filter GWAS Catalog associations for targPred and write the SNP list for the LD calculation.
#
# Usage (from the repository root, called by src/core/run_PLINK.sh):
#   Rscript src/core/process_gwas_catalog.R <gwas_dir> [year] [out_dir] [ancestry_stage]
#     gwas_dir        directory with the GWAS Catalog release files (e.g. data/inputs/GWAS_2026)
#     year            label used in the output file names (default 2026)
#     out_dir         output directory (default data/processed; the log goes to <out_dir>/logs)
#     ancestry_stage  "any" (default, production) or "initial" (sensitivity analysis)
#
# Inputs (GWAS Catalog release, e.g. https://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/02/17/):
#   gwas-catalog-download-associations-alt-full.tsv  (contents of gwas-catalog-associations_ontology-annotated-full.zip)
#   gwas-catalog-ancestry.tsv
# Outputs:
#   <out_dir>/gwas_associations_<year>.csv   filtered associations
#   <out_dir>/gwas_snps_<year>.txt           unique rsIDs, input for PLINK --ld-snp-list
#
# Filters, in this order:
#   1. Ancestry. A study is kept if at least one row of the ancestry file has
#      BROAD.ANCESTRAL.CATEGORY exactly "European". With ancestry_stage = "any" this row can be from the
#      initial (discovery) or the replication stage, so multi-ancestry studies and studies with a
#      European replication sample only are kept. With "initial", only discovery-stage rows count.
#   2. SNPs: drop SNP-SNP interactions and multi-SNP haplotypes (" x ", ";" or "," in SNPS), keep only
#      rsIDs, and drop rows with no SNP or chromosome.
#

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: process_gwas_catalog.R <gwas_dir> [year] [out_dir] [ancestry_stage]")
gwas_dir <- args[1]
year <- if (length(args) >= 2) args[2] else "2026"
out_dir <- if (length(args) >= 3) args[3] else "data/processed"
ancestry_stage <- if (length(args) >= 4) args[4] else "any"
if (!ancestry_stage %in% c("any", "initial")) stop("ancestry_stage must be 'any' or 'initial'")

# Script inputs
gwas_assoc_fn <- file.path(gwas_dir, "gwas-catalog-download-associations-alt-full.tsv")
gwas_ancestry_fn <- file.path(gwas_dir, "gwas-catalog-ancestry.tsv")
for (f in c(gwas_assoc_fn, gwas_ancestry_fn)) if (!file.exists(f)) stop("Missing input: ", f)

# Script outputs
dir.create(file.path(out_dir, "logs"), recursive = TRUE, showWarnings = FALSE)
gwas_snps_fn <- file.path(out_dir, paste0("gwas_snps_", year, ".txt"))
gwas_associations_fn <- file.path(out_dir, paste0("gwas_associations_", year, ".csv"))
log_fn <- file.path(out_dir, "logs", "process_gwas_catalog.txt")
logc <- function(...) cat(..., "\n", file = log_fn, append = TRUE)
logc("----", format(Sys.time()), "| gwas_dir:", gwas_dir, "| year:", year, "| ancestry_stage:", ancestry_stage)

# Associations. quote = "" avoids the "EOF within quoted string" error on this file.
gwas_associations <-
  read.csv(file = gwas_assoc_fn, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
           row.names = NULL, quote = "") %>%
  select(STUDY, STUDY.ACCESSION, DISEASE.TRAIT, CHR_ID, REPORTED.GENE.S., MAPPED_GENE, SNP_GENE_IDS,
         STRONGEST.SNP.RISK.ALLELE, SNPS, P.VALUE, MAPPED_TRAIT, MAPPED_TRAIT_URI, OR.or.BETA, X95..CI..TEXT.)
logc("Dimensions of gwas_associations:", dim(gwas_associations))
logc("Number of studies:", n_distinct(gwas_associations$STUDY.ACCESSION))

# 1. Ancestry filter
gwas_ancestry <- read.csv(file = gwas_ancestry_fn, sep = "\t", header = TRUE)
gwas_ancestry_eu <- gwas_ancestry %>% filter(BROAD.ANCESTRAL.CATEGORY == "European")
if (ancestry_stage == "initial") gwas_ancestry_eu <- gwas_ancestry_eu %>% filter(STAGE == "initial")

gwas_associations <- gwas_associations %>%
  filter(is.element(STUDY.ACCESSION, gwas_ancestry_eu$STUDY.ACCESSION))
logc("Dimensions after ancestry filter:", dim(gwas_associations),
     "| studies:", n_distinct(gwas_associations$STUDY.ACCESSION))

# 2. SNP filters
gwas_associations <- gwas_associations %>%
  filter(!str_detect(SNPS, " x |;|,")) %>%           # SNP-SNP interactions and haplotypes
  filter(str_detect(SNPS, pattern = "^rs")) %>%      # rsIDs only
  filter(!is.na(SNPS) & !is.na(CHR_ID)) %>%          # SNP and chromosome present
  filter(SNPS != "" & CHR_ID != "")
logc("Dimensions after SNP filters:", dim(gwas_associations),
     "| studies:", n_distinct(gwas_associations$STUDY.ACCESSION))

write.csv(gwas_associations, file = gwas_associations_fn, row.names = FALSE)

# SNP list for PLINK (one rsID per line)
gwas_snps <- gwas_associations %>% select(SNPS, CHR_ID) %>% distinct()
logc("Number of unique SNPs:", nrow(gwas_snps))
write.table(gwas_snps$SNPS, file = gwas_snps_fn, quote = FALSE, row.names = FALSE, col.names = FALSE)
