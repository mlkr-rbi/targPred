# Fig. 6, step 3b: ABC (Nasser 2021, intergenic class) enhancer-gene predictions in GRBs, categories 0/1/2 as in
# GH_exploration.R, for all GRB enhancers and for loci-associated enhancers.
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/ABC_exploration.R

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
loci_in_GRBs.df <- read.csv("data/processed/loci_in_GRBs.df.csv")

#LOG file
log_fn <- file.path("data/processed/logs", "analysis_log.txt")

# ABC dataset from fn
abc_fn <- file.path(inputs, "AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt")

# grb with targets
grbs_with_targets_fn <- file.path("data/processed/GRBs_with_targets.gr.rds")

# enhancer-transcirpt associationsf from crude_numbers
enh_transcript_fn <- file.path("data/analysis/crude_numbers/outputs/loci_EP.csv")

# list of ensembl gene ids of the targets of the GRBs
gene_ids_fn <- file.path(outputs, "genes_with_ensembl_ids.csv")

# Enhancers which fall in GRBs
# grb_enhancers_fn <- file.path(outputs, "empP_of_GRB_targets.gr.rds")
grb_enhancers_fn <- file.path(outputs, "empP_of_GRB_genes.gr.rds")




# Load data
abc <- read_tsv(abc_fn)
grb <- readRDS(grbs_with_targets_fn)
enhancer_transcript_df <- read_csv(enh_transcript_fn)
grb_enh_gr <- readRDS(grb_enhancers_fn)
gene_id <- read_csv(gene_ids_fn)



# Subset ABC, only intergenic class, other two classes are promoter and genic, but we are interested in intergenic for this analysis
abc_sub <- abc %>%
    filter(class == "intergenic") 

# Select only the columns of innterest: chr, start, end, class,name, TargetGene, TargetGeneTSS, distance, ABC.Score, powerlaw.Score, CellType
abc_sub <- abc_sub %>%
    dplyr::select(chr, start, end, class, name, TargetGene, TargetGeneTSS, distance, ABC.Score, powerlaw.Score, CellType)


# Exploring how my annotations of GRBs with targets overlap with the ABC dataset


## Add ensembl gene ids to abc dataset using gene_id dataframe
abc_sub$ensembl_id <- gene_id$ensembl_gene_id[match(abc_sub$TargetGene, gene_id$hgnc_symbol)]

## Filter out rows where ensembl_id is NA
abc_sub <- abc_sub[!is.na(abc_sub$ensembl_id), ]

## I will create a GRanges object from the ABC dataset, and then I will find overlaps with the GRBs with targets.

abc_gr <- GRanges(seqnames = abc_sub$chr,
                  ranges = IRanges(start = abc_sub$start, end = abc_sub$end),
                  TargetGene = abc_sub$TargetGene,
                  ensembl_id = abc_sub$ensembl_id,
                  ABC.Score = abc_sub$ABC.Score,
                  powerlaw.Score = abc_sub$powerlaw.Score)


abc_grb <- subsetByOverlaps(abc_gr, grb)

# get target genes from grb
#grb_targets <- str_split(grb$geneName, pattern = ",") %>% unlist() %>% unique()
grb_targets <- str_split(grb$geneName, pattern = ", ") %>% unlist() %>% unique()

# Add a column to abc_grb indicating whether the TargetGene is in the grb_targets
abc_grb$GRB.Target <- abc_grb$TargetGene %in% grb_targets



### Finding overlaps between ABC enhancer scores and checking if any F5 enhancers with significant empP values have the same target gene as the ABC enhancer

# For each enhancer, EP_match = TRUE if any overlapping significant FANTOM5 enhancer-transcript pair has the same gene.
# (Vectorised version of the original per-enhancer loop; restored from the commented-out code, 2026-12-25.)
ov <- findOverlaps(abc_grb, grb_enh_gr)
same_gene <- abc_grb$ensembl_id[queryHits(ov)] == grb_enh_gr$ensembl[subjectHits(ov)]
abc_grb$EP_match <- seq_along(abc_grb) %in% queryHits(ov)[same_gene %in% TRUE]

# category: 0 = neither, 1 = EP_match or GRB target, 2 = both
abc_grb$category <- case_when(
    abc_grb$EP_match == FALSE & abc_grb$GRB.Target == FALSE ~ 0,
    abc_grb$EP_match == TRUE & abc_grb$GRB.Target == FALSE ~ 1,
    abc_grb$EP_match == FALSE & abc_grb$GRB.Target == TRUE ~ 1,
    abc_grb$EP_match == TRUE & abc_grb$GRB.Target == TRUE ~ 2
)
saveRDS(abc_grb, file.path(outputs, "abc_grb_with_EP_match_all_enhancer-promoters.rds"))



### Finding overlaps between ABC enhancer scores and checking if any LOCI ASSOCIATED F5 enhacners with significant empP values have the same target gene as the ABC enhancer
### main difference is that this enhancer_transcript_df is derived from byGRB_list which only contains enhancers that fall in GRBs and overlap loci, while the previous one was derived from grb_enhancers which contains all enhancers that fall in GRBs regardless of whether they overlap loci or not.

# filter siginificatn and transcform enhancer_transcript_df into a GRanges object using grangesFromDataframe
enhancer_transcript_gr <- enhancer_transcript_df %>%
    filter(p_adj < 0.05)
enhancer_transcript_gr <- grangesFromDataframe(enhancer_transcript_gr, colName = enh, keep_metadata = TRUE)

# Subseting ABC enhancers that fall in GRBs and overlap disease associated enhancers

abc_grb <- subsetByOverlaps(abc_gr, grb)

# get target genes from grb
#grb_targets <- str_split(grb$geneName, pattern = ",") %>% unlist() %>% unique()
grb_targets <- str_split(grb$geneName, pattern = ", ") %>% unlist() %>% unique()

# Add a column to abc_grb indicating whether the TargetGene is in the grb_targets
abc_grb$GRB.Target <- abc_grb$TargetGene %in% grb_targets

abc_grb_sub <- subsetByOverlaps(abc_grb, enhancer_transcript_gr)

ov <- findOverlaps(abc_grb_sub, enhancer_transcript_gr)


# For each abc_grb enhancer, check if any overlapping grb_enh_gr has the same target gene
EP_match <- logical(length(abc_grb_sub))
for (i in seq_along(abc_grb_sub)) {
# for (i in 1:100) { 
    # print progress in %
    if (i %% 5000 == 0) {
        message("Processing enhancer ", i, " of ", length(abc_grb_sub), " (", round(i / length(abc_grb_sub) * 100, 2), "%)")
    }

  hits <- subjectHits(ov)[queryHits(ov) == i]
  if (length(hits) > 0) {
    # Check if any overlapping enhancer has the same target gene
    match_gene <- any(abc_grb_sub$ensembl_id[i] == enhancer_transcript_gr$ensembl[hits])
    EP_match[i] <- match_gene
  } else {
    EP_match[i] <- FALSE
  }
}
abc_grb_sub$EP_match <- EP_match

# IF EP_match is NA set to FALSE
abc_grb_sub$EP_match[is.na(abc_grb_sub$EP_match)] <- FALSE

# Make a new column named category in which: if both EP_match and GRB.Target are FALSE then get category 0, if either of those are TRUE then get category 1, if both are TRUE then get category 2
abc_grb_sub$category <- case_when(
    abc_grb_sub$EP_match == FALSE & abc_grb_sub$GRB.Target == FALSE ~ 0,
    abc_grb_sub$EP_match == TRUE & abc_grb_sub$GRB.Target == FALSE ~ 1,
    abc_grb_sub$EP_match == FALSE & abc_grb_sub$GRB.Target == TRUE ~ 1,
    abc_grb_sub$EP_match == TRUE & abc_grb_sub$GRB.Target == TRUE ~ 2
)   
saveRDS(abc_grb_sub, file.path(outputs, "abc_grb_with_loci_associated_EP.rds"))
