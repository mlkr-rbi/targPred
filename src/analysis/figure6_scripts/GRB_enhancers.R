# Fig. 6, step 1: FANTOM5 enhancer-transcript pairs inside GRBs with BH-adjusted empP < 0.05 (per chromosome),
# with the Ensembl gene ID and a flag for GRB target genes. Writes empP_of_GRB_genes.gr.rds.
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/GRB_enhancers.R
# this code generates a dataframe of F5 enhacners which form significant interactions with target genes

library(dplyr)
library(readr)
library(GenomicRanges)
library(stringr)
source("src/core/utils.R")


# Define input and output directories
inputs <- "data/analysis/figure6/inputs"
outputs <- "data/analysis/figure6/outputs"
dir.create(file.path(outputs, "plots"), recursive = TRUE, showWarnings = FALSE)

# Input files
grbs_with_targets_fn <- file.path("data/processed/GRBs_with_targets.gr.rds")


# specify the empP file for F5 enhancers
empP_fn <- file.path("data/processed/empP")


# Load data
grb <- readRDS(grbs_with_targets_fn)

# Loop throguh chromosomes and extract significant enhancers for each target gene
significant_enhancers_list <- list()

# Loop through each chromosome
for (chr in c(1:22, "X")) {

# Print progress
  message("Processing chromosome: ", chr)
    
  empP_chr <- file.path(empP_fn, paste0("empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr", chr, ".txt"))
  # (the empP files of the 2026 run have no chr column; the chromosome comes from enh_pos)
  empP_data <- read.table(empP_chr, sep=" ", header=TRUE, stringsAsFactors=FALSE, fill=TRUE)

  # Transform the empP data into a GRanges object using grangesFromDataframe 
  empP_gr <- grangesFromDataframe(empP_data, colName = enh_pos, keep_metadata = TRUE)

  # Subset empP_gr which fall into GRBs and perform FDR correction of empP
  empP_gr <- subsetByOverlaps(empP_gr, grb)

  # Perform FDR correction of empP values
  empP_gr$empP_adj <- p.adjust(empP_gr$empP_median_twoTailed, method = "fdr")

  # Subset empP_gr to keep only significant enhancers (empP_adj < 0.05)
  empP_gr_significant <- empP_gr[empP_gr$empP_adj < 0.05]

  # Flag if the geneName is a target gene in the GRB
  target_genes <- str_split(unique(grb$ENSEMBLGeneID), pattern = ", ") %>% unlist() %>% unique()
  # Get matching geneNames from grb
  grb_geneNames <- str_split(grb$geneName, pattern = ", ") %>% unlist() %>% unique()


  # add a column with ensembl gene ids from gene (split by comma) and check if any of the gene ids in the list are in the target_genes list
  empP_gr_significant$ensembl <- str_split(empP_gr_significant$gene, pattern = ":", simplify = TRUE)[,1] 

  # add a column to empP_gr_significant that indicates whether any of the ensembl gene ids in the list are in the target_genes list

  empP_gr_significant$targetGene <- empP_gr_significant$ensembl %in% target_genes

  # filter only target genes
  # empP_gr_significant_target <- empP_gr_significant[empP_gr_significant$targetGene == TRUE]

  # Add the significant enhancers for this chromosome to the list
  significant_enhancers_list[[chr]] <- empP_gr_significant
}

ep_grbs <- GRanges()

for(i in names(significant_enhancers_list)){
  message("Number of significant enhancers for chromosome ", i, ": ", length(significant_enhancers_list[[i]]))
  ep_grbs <- c(ep_grbs, significant_enhancers_list[[i]])

}

# Save as granges object

saveRDS(ep_grbs, file.path(outputs, "empP_of_GRB_genes.gr.rds"))

