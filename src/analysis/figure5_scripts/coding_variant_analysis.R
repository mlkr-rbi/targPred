# Fig. 5A, step 3: SNP-trait pairs of loci_in_GRBs.df.csv whose trait has ClinVar genes; counts pairs supported
# by GRB target genes and/or GWAS genes; Venn diagram and supplementary tables.
#   cd <project_dir> && Rscript src/analysis/figure5_scripts/coding_variant_analysis.R

library(dplyr)
library(purrr)
library(stringr)
library(ggplot2)
library(VennDiagram)


# Define input and output directories
inputs <- "data/analysis/figure5/inputs"
outputs <- "data/analysis/figure5/outputs"
dir.create(outputs, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(outputs, "analysis_log.txt")

# Parse gene strings robustly so matching and deduplication are stable.
parse_genes <- function(x) {
    if (is.na(x) || !nzchar(trimws(x))) {
        return(character(0))
    }

    x %>%
        as.character() %>%
        str_replace_all("\\|", ",") %>%
        str_replace_all(";", ",") %>%
        str_replace_all("\\band\\b", ",") %>%
        str_split(",") %>%
        unlist() %>%
        str_trim() %>%
        discard(~ .x == "" || is.na(.x)) %>%
        str_remove(":.*$") %>%
        unique()
}

collapse_genes <- function(x) {
    genes <- x %>%
        as.character() %>%
        map(parse_genes) %>%
        unlist() %>%
        unique() %>%
        sort()

    if (length(genes) == 0) {
        return(NA_character_)
    }

    paste(genes, collapse = ", ")
}

# Add a title to log file
write(sprintf("### Coding variant analysis log ###"), file = log_file, append = TRUE)

# Load clinvar_gene_disease_mappings.csv
clinvar_mappings_file <- file.path(outputs, "clinvar_gene_disease_mappings.csv")
clinvar_mappings <- read.csv(clinvar_mappings_file, header = TRUE, stringsAsFactors = FALSE)

# Load loci_in_GRBs.df
loci_in_GRBs.df <- read.csv(file.path("data","processed","loci_in_GRBs.df.csv"), stringsAsFactors = FALSE)

# Separate MAPPED_TRAIT_URI and save the last part as Ontology_ID
loci_in_GRBs.df <- loci_in_GRBs.df %>%
    mutate(Ontology_ID = str_replace(str_extract(MAPPED_TRAIT_URI, "[^/]+$"), "_", ":"))

# ClinVar pairs
clinvar_pairs <- paste(clinvar_mappings$Final_ID, clinvar_mappings$GENEINFO, sep = "_")


# Subset loci_in_GRBs.df to only include rows where Ontology_ID is in clinvar_mappings$Final_ID
loci_in_GRBs_sub <- loci_in_GRBs.df %>%
    filter(Ontology_ID %in% clinvar_mappings$Final_ID) %>%
    # Remove STUDY, STUDY_ACCESSION and "OR.or.BETA", "X95..CI..TEXT." columns and then select unique rows
    select(-c(STUDY.ACCESSION,P.VALUE)) %>%
    distinct() %>%
    group_by(SNPS, Ontology_ID) %>%
    summarise(
        across(-c(GRB_GENES, GWAS_GENES), ~ first(.x)),
        GRB_GENES = collapse_genes(GRB_GENES),
        GWAS_GENES = collapse_genes(GWAS_GENES),
        .groups = "drop"
    )

# Log the number of rows in loci_in_GRBs_sub to log file
write(sprintf("Number of rows in loci_in_GRBs_sub which is filtered for disease ontologies present in clinvar mappings: %d", nrow(loci_in_GRBs_sub)), file = log_file, append = TRUE)

# Log the number of unique Ontology_IDs in loci_in_GRBs_sub to log file
write(sprintf("Number of unique disease ontologies (traits) in loci_in_GRBs_sub: %d", length(unique(loci_in_GRBs_sub$Ontology_ID))), file = log_file, append = TRUE)

# Build ClinVar gene sets per ontology for robust row-wise matching.
clinvar_by_ontology_df <- clinvar_mappings %>%
    mutate(ClinVar_gene_symbol = str_remove(GENEINFO, ":.*$")) %>%
    group_by(Final_ID) %>%
    summarise(
        ClinVar_genes = list(unique(na.omit(parse_genes(paste(ClinVar_gene_symbol, collapse = ","))))),
        ClinVar_genes_str = paste(sort(unique(na.omit(parse_genes(paste(ClinVar_gene_symbol, collapse = ","))))), collapse = ", "),
        .groups = "drop"
    )

clinvar_by_ontology <- stats::setNames(clinvar_by_ontology_df$ClinVar_genes, clinvar_by_ontology_df$Final_ID)


# Loop through loci_in_GRBs_sub and for each row, check if any of the genes in GRB_GENES or GWAS_GENES are in the corresponding ClinVar_genes for that Ontology_ID, and if so add a new column "ClinVar_Mapping" with value "Yes", otherwise "No"
# Pre-initialize columns
loci_in_GRBs_sub$ClinVar_Mapping_GRB <- NA_character_
loci_in_GRBs_sub$ClinVar_Mapping_GWAS <- NA_character_
loci_in_GRBs_sub$ClinVar_Mapping <- NA_character_

for(i in seq_len(nrow(loci_in_GRBs_sub))) {
    ontology_id <- loci_in_GRBs_sub$Ontology_ID[i]
    grb_genes <- parse_genes(loci_in_GRBs_sub$GRB_GENES[i])
    gwas_genes <- parse_genes(loci_in_GRBs_sub$GWAS_GENES[i])
    clinvar_genes <- clinvar_by_ontology[[ontology_id]]

    if (is.null(clinvar_genes)) {
        clinvar_genes <- character(0)
    }

    if(length(intersect(grb_genes, clinvar_genes)) > 0) {
        loci_in_GRBs_sub$ClinVar_Mapping_GRB[i] <- "Yes"
        loci_in_GRBs_sub$ClinVar_Mapping[i] <- "Yes"
    }
    if(length(intersect(gwas_genes, clinvar_genes)) > 0) {
        loci_in_GRBs_sub$ClinVar_Mapping_GWAS[i] <- "Yes"
        loci_in_GRBs_sub$ClinVar_Mapping[i] <- "Yes"
    }
    if(length(intersect(grb_genes, clinvar_genes)) == 0 && length(intersect(gwas_genes, clinvar_genes)) == 0) {
        loci_in_GRBs_sub$ClinVar_Mapping[i] <- "No"
    }
}

# Set those NAs to "No" for the GRB and GWAS specific columns
loci_in_GRBs_sub$ClinVar_Mapping_GRB[is.na(loci_in_GRBs_sub$ClinVar_Mapping_GRB)] <- "No"
loci_in_GRBs_sub$ClinVar_Mapping_GWAS[is.na(loci_in_GRBs_sub$ClinVar_Mapping_GWAS)] <- "No"

# Supplemental table at SNP-trait mapping level. Venn counts are computed from this table.
clinvar_sup_table <- loci_in_GRBs_sub %>%
    filter(ClinVar_Mapping == "Yes") %>%
    select(SNPS, Ontology_ID, MAPPED_TRAIT, GRB_GENES, GWAS_GENES, ClinVar_Mapping_GRB, ClinVar_Mapping_GWAS) %>%
    distinct(SNPS, Ontology_ID, .keep_all = TRUE) %>%
    arrange(SNPS, Ontology_ID)

# Separate table mapping each trait to its ClinVar genes.
clinvar_trait_gene_table <- clinvar_by_ontology_df %>%
    rename(Ontology_ID = Final_ID, ClinVar_GENES = ClinVar_genes_str) %>%
    left_join(loci_in_GRBs_sub %>% distinct(Ontology_ID, MAPPED_TRAIT), by = "Ontology_ID") %>%
    select(Ontology_ID, MAPPED_TRAIT, ClinVar_GENES) %>%
    filter(!is.na(MAPPED_TRAIT)) %>%
    arrange(Ontology_ID)

# SNP-level supplemental table (one row per SNP) for direct variant-level reporting.
clinvar_sup_table_snps <- loci_in_GRBs_sub %>%
    group_by(SNPS) %>%
    summarise(
        ClinVar_Mapping = if_else(any(ClinVar_Mapping == "Yes"), "Yes", "No"),
        ClinVar_Mapping_GRB = if_else(any(ClinVar_Mapping_GRB == "Yes"), "Yes", "No"),
        ClinVar_Mapping_GWAS = if_else(any(ClinVar_Mapping_GWAS == "Yes"), "Yes", "No"),
        Ontology_ID = paste(sort(unique(Ontology_ID)), collapse = "; "),
        MAPPED_TRAIT = paste(sort(unique(MAPPED_TRAIT)), collapse = "; "),
        .groups = "drop"
    ) %>%
    filter(ClinVar_Mapping == "Yes") %>%
    arrange(SNPS)

# Map to log total number of SNP-trait-gene mappings with ClinVar evidence, and how many of those are supported by GRB genes, GWAS genes or both
total_mappings <- nrow(clinvar_sup_table)
grb_supported <- sum(clinvar_sup_table$ClinVar_Mapping_GRB == "Yes")
gwas_supported <- sum(clinvar_sup_table$ClinVar_Mapping_GWAS == "Yes")
both_supported <- sum(clinvar_sup_table$ClinVar_Mapping_GRB == "Yes" & clinvar_sup_table$ClinVar_Mapping_GWAS == "Yes")
write(sprintf("Total SNP-trait-gene mappings with ClinVar evidence: %d", total_mappings), file = log_file, append = TRUE)
write(sprintf("Number of mappings supported by GRB genes: %d", grb_supported), file = log_file, append = TRUE)
write(sprintf("Number of mappings supported by GWAS genes: %d", gwas_supported), file = log_file, append = TRUE)
write(sprintf("Number of mappings supported by both GRB and GWAS genes: %d", both_supported), file = log_file, append = TRUE)
write(sprintf("Rows in supplementary mapping-level table: %d", nrow(clinvar_sup_table)), file = log_file, append = TRUE)
write(sprintf("Rows in supplementary SNP-level table: %d", nrow(clinvar_sup_table_snps)), file = log_file, append = TRUE)

# Log number of traits with ClinVar supported mappings, and how many of those are supported by GRB genes, GWAS genes or both
traits_with_clinvar_mappings <- length(unique(loci_in_GRBs_sub$Ontology_ID[loci_in_GRBs_sub$ClinVar_Mapping == "Yes"]))
traits_with_grb_supported_mappings <- length(unique(loci_in_GRBs_sub$Ontology_ID[loci_in_GRBs_sub$ClinVar_Mapping_GRB == "Yes"]))
traits_with_gwas_supported_mappings <- length(unique(loci_in_GRBs_sub$Ontology_ID[loci_in_GRBs_sub$ClinVar_Mapping_GWAS == "Yes"]))
traits_with_both_supported_mappings <- length(unique(loci_in_GRBs_sub$Ontology_ID[loci_in_GRBs_sub$ClinVar_Mapping_GRB == "Yes" & loci_in_GRBs_sub$ClinVar_Mapping_GWAS == "Yes"]))
write(sprintf("Number of traits with ClinVar supported mappings: %d", traits_with_clinvar_mappings), file = log_file, append = TRUE)
write(sprintf("Number of traits with GRB supported mappings: %d", traits_with_grb_supported_mappings), file = log_file, append = TRUE)
write(sprintf("Number of traits with GWAS supported mappings: %d", traits_with_gwas_supported_mappings), file = log_file, append = TRUE)
write(sprintf("Number of traits with both GRB and GWAS supported mappings: %d", traits_with_both_supported_mappings), file = log_file, append = TRUE)


# Create a Venn diagram comparing GWAS and GRB supported mappings
library(VennDiagram)
venn.plot2 <- draw.pairwise.venn(
    area1 = grb_supported,
    area2 = gwas_supported,
    cross.area = both_supported,
    category = c("GRB", "GWAS"),
    # fill = c("#4E7DD9", "#D9A60D"),
    fill = c("red", "gray30"), 
    lty = "solid",    # set border line type to solid
    col = c("black", "black"), # set border color to black
    lwd = 1,          # set border line width to be thinner
    alpha = 0.7,
    cex = 0.7,         # decreased font size
    cat.cex = 1,     # decreased category font size
    cat.pos = c(-20, 20),
    cat.dist = c(0.05, 0.05),
    scaled = TRUE,   # decrease circle size
    euler.d = TRUE, # keep as Venn, not Euler
    ext.text = FALSE, # external text
    sep.dist = 0.1, # separation distance
    rotation.degree = 0,
    # Make circles more eliptic by adjusting the height and width
    height = 0.6,    # decrease height for more ellipse
    width = 1        # keep width as is
)
dev.off()
png(filename = file.path(outputs, "clinvar_mapping_venn_GRB_GWAS.png"), width = 800, height = 800, res = 600)
grid.draw(venn.plot2)
dev.off()

svg(filename = file.path(outputs, "clinvar_mapping_venn_GRB_GWAS.svg"), width = 800/600, height = 800/600)
grid.draw(venn.plot2)
dev.off()


# Create a log entry titled PAPER 
write(sprintf("### PAPER ###"), file = log_file, append = TRUE)
# Write number of loci in GRBs with ClinVar Mapping = Yes
num_loci_with_clinvar_mapping <- sum(loci_in_GRBs_sub$ClinVar_Mapping == "Yes")
write(sprintf("Number of variants in GRBs with ClinVar Mapping = Yes: %d", num_loci_with_clinvar_mapping), file = log_file, append = TRUE)

# save loci_in_GRBs_sub to csv
write.csv(loci_in_GRBs_sub, file.path(outputs, "loci_in_GRBs_clnv.csv"), row.names = FALSE) 
write.csv(clinvar_sup_table, file.path(outputs, "clinvar_supplementary_table.csv"), row.names = FALSE)
write.csv(clinvar_sup_table_snps, file.path(outputs, "clinvar_supplementary_table_snps.csv"), row.names = FALSE)
write.csv(clinvar_trait_gene_table, file.path(outputs, "clinvar_trait_gene_table.csv"), row.names = FALSE)
