# Fig. 6, step 3c: cS2G SNP-gene scores for SNP-trait pairs also in loci_in_GRBs.df.csv, categories 0/1/2 as in
# GH_exploration.R (enhancer match through the SNP's LD block).
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/cS2G_exploration.R
library(tidyverse)
library(readxl)
library(stringr)
library(dplyr)
library(GenomicRanges)
# library(caret)
# library(UpSetR)

source("src/core/utils.R")

# Define input and output directories
inputs <- "data/analysis/figure6/inputs"
outputs <- "data/analysis/figure6/outputs"
dir.create(file.path(outputs, "plots"), recursive = TRUE, showWarnings = FALSE)

# Load TargPred dataset and validated GWAS variants
loci_in_GRBs_fn <- file.path("data/processed/loci_in_GRBs.df.csv")

#LOG file
log_fn <- file.path("data/processed/logs", "analysis_log.txt")

# Define open_targets tsv file
# open_targets_fn <- file.path(inputs, "gwas_gold_standards.191108.tsv")

# cS2G dataset
cs2g_fn <- file.path(inputs, "gwas_catalog_cS2G/gwas_catalog_v1.0-associations_e100_r2021-02-25.annot")

# grb with targets
grbs_with_targets_fn <- file.path("data/processed/GRBs_with_targets.gr.rds")

# enhancer-transcirpt associationsf from crude_numbers
enh_transcript_fn <- file.path("data/analysis/crude_numbers/outputs/loci_EP.csv")

# list of ensembl gene ids of the targets of the GRBs
gene_ids_fn <- file.path(outputs, "genes_with_ensembl_ids.csv")

# Enhancers which fall in GRBs
# grb_enhancers_fn <- file.path(outputs, "empP_of_GRB_targets.gr.rds")
grb_enhancers_fn <- file.path(outputs, "empP_of_GRB_genes.gr.rds")

# Gwas data
gwas_fn <- file.path("data/processed/gwas_associations_2026.csv")



# Load data

cs2g <- read_tsv(cs2g_fn)
loci_in_GRBs <- read.csv(loci_in_GRBs_fn)
grb <- readRDS(grbs_with_targets_fn)
enhancer_transcript_df <- read_csv(enh_transcript_fn)
# grb_enh_gr <- readRDS(grb_enhancers_fn)
gene_id <- read_csv(gene_ids_fn)
gwas <- read_csv(gwas_fn)


# Get unique DISEASE AND MAPPED traits
traits <- gwas %>%
    select(DISEASE.TRAIT, MAPPED_TRAIT) %>%
    distinct()


# Add DISEASE_TRAIT to loci_in_GRBs by matching MAPPED_TRAIT to DISEASE_TRAIT in gwas
loci_in_GRBs <- loci_in_GRBs %>%
    left_join(traits , by = "MAPPED_TRAIT")



# Check how many SNP-TRAIT associations are present in both datasets

# Create unique SNP-TRAIT pairs for both datasets
cs2g_pairs <- cs2g %>%
    select(SNP, DISEASE.TRAIT) %>%
    distinct()

loci_pairs <- loci_in_GRBs %>%
    select(SNPS, DISEASE.TRAIT, LDblock) %>%
    distinct()

# Find intersection
common_pairs <- inner_join(cs2g_pairs, loci_pairs, by = c("SNP" = "SNPS", "DISEASE.TRAIT" = "DISEASE.TRAIT"))
# Print the number of common SNP-TRAIT associations
cat("Number of SNP-TRAIT associations present in both datasets:", nrow(common_pairs), "\n")

# select cs2g rows which have matching SNPs in loci but do not have common pairs
cs2g_matching_snps <- cs2g %>%
    filter(SNP %in% loci_in_GRBs$SNPS) %>%
    anti_join(common_pairs, by = c("SNP", "DISEASE.TRAIT"))

# Print the number of such cs2g rows
cat("Number of cs2g rows with matching SNPs in loci but not common pairs:", nrow(cs2g_matching_snps), "\n")

# Subset s2g for those in common_pairs
cs2g_sub <- cs2g %>%
    semi_join(common_pairs, by = c("SNP", "DISEASE.TRAIT")) %>%
    left_join(
        common_pairs %>% distinct(SNP, DISEASE.TRAIT, LDblock),
        by = c("SNP", "DISEASE.TRAIT")
    )
# Add an ensembl id to cs2g_sub
cs2g_sub <- cs2g_sub %>%
    left_join(gene_id, by = c("gene" = "hgnc_symbol"))

# Remove rows with NA ensembl ids
cs2g_sub <- cs2g_sub %>%
    filter(!is.na(ensembl_gene_id))


# Add a label if the gene is a target gene
#grb_targets <- str_split(grb$geneName, pattern = ",") %>% unlist() %>% unique()
grb_targets <- str_split(grb$geneName, pattern = ", ") %>% unlist() %>% unique()

cs2g_sub$GRB.Target <- cs2g_sub$gene %in% grb_targets

# Transform enhancer_transcript_df into a GRanges object using grangesFromDataframe
# Subset enhancer_transcript_df to keep only significant enhancers (p_adj < 0.05) 
enhancer_transcript_df <- enhancer_transcript_df %>%
    filter(p_adj < 0.05) 

enhancer_transcript_gr <- grangesFromDataframe(enhancer_transcript_df, colName=enh)

# Transform cs2g_sub into a GRanges object with grangesFromDataframe
cs2g_gr <- grangesFromDataframe(cs2g_sub, colName = LDblock, keep_metadata = TRUE)
                
# Find overlaps between cs2g_gr and enhancer_transcript_gr
ov <- findOverlaps(cs2g_gr, enhancer_transcript_gr)

EP_match <- logical(length(cs2g_gr))
for (i in seq_along(cs2g_gr)) {
    # print progress in %
    if (i %% 5000 == 0) {
        message("Processing enhancer ", i, " of ", length(cs2g_gr), " (", round(i / length(cs2g_gr) * 100, 2), "%)")
    }
    hits <- subjectHits(ov)[queryHits(ov) == i]
    if (length(hits) > 0) {
        # Check if any overlapping enhancer has the same target gene
        match_gene <- any(cs2g_gr$ensembl_gene_id[i] == enhancer_transcript_gr$ensembl[hits])
        EP_match[i] <- match_gene
    } else {
        EP_match[i] <- FALSE
    }
}

# Add EP_match to cs2g_gr metadata
cs2g_gr$EP_match <- EP_match


# Make a new column named category in which: if both EP_match and GRB.Target are FALSE then get category 0, if either of those are TRUE then get category 1, if both are TRUE then get category 2
cs2g_gr$category <- case_when(
    cs2g_gr$EP_match == FALSE & cs2g_gr$GRB.Target == FALSE ~ 0,
    cs2g_gr$EP_match == TRUE & cs2g_gr$GRB.Target == FALSE ~ 1,
    cs2g_gr$EP_match == FALSE & cs2g_gr$GRB.Target == TRUE ~ 1,
    cs2g_gr$EP_match == TRUE & cs2g_gr$GRB.Target == TRUE ~ 2
)  

# Save cs2g_gr as an rds file
saveRDS(cs2g_gr, file.path(outputs, "cs2g_gr.rds"))
