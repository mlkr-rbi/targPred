# Fig. 6, step 3a: GeneHancer v5.16 enhancer-gene associations in GRBs, each put in category 0/1/2
# (1 point each for: the gene is a GRB target; a significant FANTOM5 enhancer overlapping it links to the same gene).
# Two sets: all GRB enhancers (empP_of_GRB_genes.gr.rds) and loci-associated enhancers (loci_EP.csv, p_adj < 0.05).
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/GH_exploration.R

library(tidyverse)
library(readxl)
library(stringr)
library(dplyr)
library(GenomicRanges)
library(grid)

source("src/core/utils.R")

# Define input and output directories
inputs <- "data/analysis/figure6/inputs"
outputs <- "data/analysis/figure6/outputs"
dir.create(file.path(outputs, "plots"), recursive = TRUE, showWarnings = FALSE)

# Load TargPred dataset and validated GWAS variants
loci_in_GRBs.df <- read.csv("data/processed/loci_in_GRBs.df.csv")

#LOG file
log_fn <- file.path("data/processed/logs", "analysis_log.txt")

# Define genehancer associations files and hg19 gene annotation file
genehancer_assoc_fn <- file.path(inputs, "GeneHancer", "GeneHancer_AnnotSV_gene_association_scores_v5.16.txt")
genehancer_hg19_fn <- file.path(inputs, "GeneHancer", "GeneHancer_AnnotSV_hg19_v5.16.txt")

# Define grb with targets
grbs_with_targets_fn <- file.path("data/processed/GRBs_with_targets.gr.rds")

# GRB enhancers with target genes and empP values
grb_enhancers_fn <- file.path(outputs, "empP_of_GRB_genes.gr.rds")

# enhancer-transcirpt associationsf from crude_numbers
enh_transcript_fn <- file.path("data/analysis/crude_numbers/outputs/loci_EP.csv")





# Load data
genehancer_assoc <- read_tsv(genehancer_assoc_fn)
genehancer_hg19 <- read_tsv(genehancer_hg19_fn)
grb <- readRDS(grbs_with_targets_fn)
grb_enhancers <- readRDS(grb_enhancers_fn)
enhancer_transcript_df <- read_csv(enh_transcript_fn)

# combine genehancer_assoc and genehancer_hg19 to get a GRanges object with gene-enhancer associations and genomic coordinates of enhancers
gh_enhancers<- genehancer_assoc %>%
    left_join(genehancer_hg19, by = c("GHid" = "GHid")) %>%
    filter(!is.na(chromosome)) %>%
    filter(!is.na(start)) %>%
    filter(!is.na(end))

# Create a new column in gh_enhancer with ensembl gene ids from symbol using biomaRt
# ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
# genes <- getBM(attributes = c("hgnc_symbol", "ensembl_gene_id"), mart = ensembl)

# # Save genes with ensembl ids for future use
# write.csv(genes, file.path(outputs, "genes_with_ensembl_ids.csv"), row.names = FALSE)
# The biomaRt query above is not used: genes_with_ensembl_ids.csv is written by gene_ids.R from the hg19 Ensembl
# annotation of the core pipeline (data/inputs/genes.hg19.ensembl.rds).

# read genes 
genes <- read.csv(file.path(outputs, "genes_with_ensembl_ids.csv"))

gh_enhancers <- gh_enhancers %>%
    left_join(genes, by = c("symbol" = "hgnc_symbol"))

gh_enhancers_gr <- GRanges(seqnames = gh_enhancers$chromosome,
                            ranges = IRanges(start = gh_enhancers$start, end = gh_enhancers$end),
                            symbol = gh_enhancers$symbol,
                            GHid = gh_enhancers$GHid,
                            score = gh_enhancers$combined_score,
                            is_elite = gh_enhancers$is_elite,
                            ensembl_gene_id = gh_enhancers$ensembl_gene_id)


# Subset gh_enhancers_gr to only those that overlap with GRBs
gh_enhancers_gr <- subsetByOverlaps(gh_enhancers_gr, grb)


# Add a column indicating whether the enhancer overlaps with a GRB target gene
grb_targets <- str_split(grb$ENSEMBLGeneID, pattern = ", ") %>% unlist() %>% unique()

# Add a column to gh_enhancers_gr indicating whether the TargetGene is in the grb_targets
gh_enhancers_gr$GRB.Target <- gh_enhancers_gr$ensembl_gene_id %in% grb_targets


#### OVERLAPPING GH WITH ALL GRB ENHANCERS ####

# For each enhancer, EP_match = TRUE if any overlapping significant FANTOM5 enhancer-transcript pair has the same gene.
# (Vectorised version of the original per-enhancer loop; restored from the commented-out code, 2026-12-25.)
ov <- findOverlaps(gh_enhancers_gr, grb_enhancers)
same_gene <- gh_enhancers_gr$ensembl_gene_id[queryHits(ov)] == grb_enhancers$ensembl[subjectHits(ov)]
gh_enhancers_gr$EP_match <- seq_along(gh_enhancers_gr) %in% queryHits(ov)[same_gene %in% TRUE]

# category: 0 = neither, 1 = EP_match or GRB target, 2 = both
gh_enhancers_gr$category <- case_when(
    gh_enhancers_gr$EP_match == FALSE & gh_enhancers_gr$GRB.Target == FALSE ~ 0,
    gh_enhancers_gr$EP_match == TRUE & gh_enhancers_gr$GRB.Target == FALSE ~ 1,
    gh_enhancers_gr$EP_match == FALSE & gh_enhancers_gr$GRB.Target == TRUE ~ 1,
    gh_enhancers_gr$EP_match == TRUE & gh_enhancers_gr$GRB.Target == TRUE ~ 2
)
saveRDS(gh_enhancers_gr, file.path(outputs, "gh_enhancers_with_EP_match_all_enhancer-promoters.rds"))


### Finding overlaps between GH enhancer scores and checking if any LOCI ASSOCIATED F5 enhacners with significant empP values have the same target gene as the GH enhancer
### main difference is that this enhancer_transcript_df is derived from byGRB_list which only contains enhancers that fall in GRBs and overlap loci, while the previous one was derived from grb_enhancers which contains all enhancers that fall in GRBs regardless of whether they overlap loci or not.



# filter siginificatn and transcform enhancer_transcript_df into a GRanges object using grangesFromDataframe
enhancer_transcript_gr <- enhancer_transcript_df %>%
    filter(p_adj < 0.05)
enhancer_transcript_gr <- grangesFromDataframe(enhancer_transcript_gr, colName = enh, keep_metadata = TRUE)

gh_enhancers_gr_sub <- subsetByOverlaps(gh_enhancers_gr, enhancer_transcript_gr)

ov <- findOverlaps(gh_enhancers_gr_sub, enhancer_transcript_gr)

EP_match <- logical(length(gh_enhancers_gr_sub))
for (i in seq_along(gh_enhancers_gr_sub)) {
# for (i in 1:100) { 
    # print progress in %
    if (i %% 5000 == 0) {
        message("Processing enhancer ", i, " of ", length(gh_enhancers_gr_sub), " (", round(i / length(gh_enhancers_gr_sub) * 100, 2), "%)")
    }

  hits <- subjectHits(ov)[queryHits(ov) == i]
  if (length(hits) > 0) {
    # Check if any overlapping enhancer has the same target gene
    match_gene <- any(gh_enhancers_gr_sub$ensembl_gene_id[i] == enhancer_transcript_gr$ensembl[hits])
    EP_match[i] <- match_gene
  } else {
    EP_match[i] <- FALSE
  }
}

gh_enhancers_gr_sub$EP_match <- EP_match

# IF EP_match is NA set to FALSE
gh_enhancers_gr_sub$EP_match[is.na(gh_enhancers_gr_sub$EP_match)] <- FALSE

# Make a new column named category in which: if both EP_match and GRB.Target are FALSE then get category 0, if either of those are TRUE then get category 1, if both are TRUE then get category 2
gh_enhancers_gr_sub$category <- case_when(
    gh_enhancers_gr_sub$EP_match == FALSE & gh_enhancers_gr_sub$GRB.Target == FALSE ~ 0,
    gh_enhancers_gr_sub$EP_match == TRUE & gh_enhancers_gr_sub$GRB.Target == FALSE ~ 1,
    gh_enhancers_gr_sub$EP_match == FALSE & gh_enhancers_gr_sub$GRB.Target == TRUE ~ 1,
    gh_enhancers_gr_sub$EP_match == TRUE & gh_enhancers_gr_sub$GRB.Target == TRUE ~ 2
)   
saveRDS(gh_enhancers_gr_sub, file.path(outputs, "gh_enhancers_with_loci_associated_EP.rds"))