# Fig. 5B: Alsheikh 2022 validated GWAS genes joined to loci_in_GRBs.df.csv by SNP and trait; counts SNP-trait pairs
# supported by GRB target genes and/or GWAS genes; Venn diagram and supplementary tables.
#   cd <project_dir> && Rscript src/analysis/figure5_scripts/alsheik2022_analysis.R
library(tidyverse)
library(readxl)
library(stringr)
library(VennDiagram)


# Define input and output directories
inputs <- "data/analysis/figure5/inputs"
outputs <- "data/analysis/figure5/outputs"
dir.create(outputs, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(outputs, "analysis_log.txt")

# Split gene lists robustly and normalize tokens so matching is stable.
parse_genes <- function(x) {
    if (is.na(x) || !nzchar(trimws(x))) {
        return(character(0))
    }

    x %>%
        as.character() %>%
        str_replace_all("\\band\\b", ",") %>%
        str_split(",") %>%
        unlist() %>%
        str_trim() %>%
        discard(~ .x == "" || is.na(.x)) %>%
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

# Load TargPred dataset and validated GWAS variants
loci_in_GRBs.df <- read.csv("data/processed/loci_in_GRBs.df.csv")
validation_df <- read_excel(file.path(inputs, "Alsheikh2022_309_GWAS.xlsx")) %>%
  as.data.frame() 


# Separating rows by GWAS_MAPPED_TRAIT
validation_df_trait_sep <- validation_df %>%
    separate_rows(GWAS_MAPPED_TRAIT, sep = ",") %>%
    mutate(GWAS_MAPPED_TRAIT = str_trim(GWAS_MAPPED_TRAIT)) %>%
    arrange(GWAS_SNP)

# Put title in the log file as Alsheikh2022 validation analysis log
write(sprintf("### Alsheikh2022 validation analysis log ###"), file = log_file, append = TRUE)
# Log the number of rows in validation_df and validation_df_trait_sep to log file
write(sprintf("Number of rows in validation_df: %d", nrow(validation_df)), file = log_file, append = TRUE)
write(sprintf("Number of rows in validation_df - after trait separation: %d", nrow(validation_df_trait_sep)), file = log_file, append = TRUE)

loci_in_GRBs_collapsed <- loci_in_GRBs.df %>%
    select(SNPS, MAPPED_TRAIT, GRB_GENES, GWAS_GENES) %>%
    mutate(MAPPED_TRAIT = str_trim(MAPPED_TRAIT)) %>%
    group_by(SNPS, MAPPED_TRAIT) %>%
    summarise(
        GRB_GENES = collapse_genes(GRB_GENES),
        GWAS_GENES = collapse_genes(GWAS_GENES),
        .groups = "drop"
    )

validation_df_trait_joined <- validation_df_trait_sep %>%
    select(GWAS_SNP, Target_GENES = `Target Gene`, GWAS_MAPPED_TRAIT, Closest_Target_Gene_TSS_Dist) %>%
    left_join(loci_in_GRBs_collapsed, by = c("GWAS_SNP" = "SNPS", "GWAS_MAPPED_TRAIT" = "MAPPED_TRAIT")) %>%
    arrange(Closest_Target_Gene_TSS_Dist) %>%
    distinct()

# Log the number of rows in validation_df_trait_joined to log file
write(sprintf("Number of rows in validation_df - after joining with loci_in_GRBs.df by SNPs and MAPPED_TRAIT: %d", nrow(validation_df_trait_joined)), file = log_file, append = TRUE)

# Loop through validation_df_trait_joined and for each row, check if the Target_GENES is present in the GRB_GENES or GWAS_GENES columns, and if so add a new column "Val_Mapping" with value "Yes", otherwise "No", add two other columns "GRB_Mapping" and "GWAS_Mapping" to indicate if the Target_GENES is present in GRB_GENES or GWAS_GENES columns respectively
validation_df_trait_joined$Val_Mapping <- sapply(1:nrow(validation_df_trait_joined), function(i) {
    target_genes <- parse_genes(validation_df_trait_joined$Target_GENES[i])
    grb_genes <- parse_genes(validation_df_trait_joined$GRB_GENES[i])
    gwas_genes <- parse_genes(validation_df_trait_joined$GWAS_GENES[i])
    if (any(target_genes %in% grb_genes) || any(target_genes %in% gwas_genes)) "Yes" else "No"
})

validation_df_trait_joined$GRB_Mapping <- sapply(1:nrow(validation_df_trait_joined), function(i) {
    target_genes <- parse_genes(validation_df_trait_joined$Target_GENES[i])
    grb_genes <- parse_genes(validation_df_trait_joined$GRB_GENES[i])
    if (any(target_genes %in% grb_genes)) "Yes" else "No"
})

validation_df_trait_joined$GWAS_Mapping <- sapply(1:nrow(validation_df_trait_joined), function(i) {
    target_genes <- parse_genes(validation_df_trait_joined$Target_GENES[i])
    gwas_genes <- parse_genes(validation_df_trait_joined$GWAS_GENES[i])
    if (any(target_genes %in% gwas_genes)) "Yes" else "No"
})


# write the validation_df_trait_joined to outputs directory
write.csv(validation_df_trait_joined, file.path(outputs, "alsheik2022_validation_df_trait_joined.csv"), row.names = FALSE)

print(head(validation_df_trait_joined))

# Filter rows used in Venn diagram (Val_Mapping == "Yes") and select required columns
alsheik_sup_table <- validation_df_trait_joined %>%
    filter(Val_Mapping == "Yes") %>%
    select(GWAS_SNP, Target_GENES, GWAS_MAPPED_TRAIT,GRB_GENES, GWAS_GENES, GRB_Mapping, GWAS_Mapping) %>%
    distinct(GWAS_SNP, Target_GENES, GWAS_MAPPED_TRAIT, .keep_all = TRUE) %>%
    arrange(GWAS_SNP)

# SNP-level support table for direct comparison with SNP-level Venn counts.
alsheik_sup_table_snps <- validation_df_trait_joined %>%
    group_by(GWAS_SNP) %>%
    summarise(
        Val_Mapping = if_else(any(Val_Mapping == "Yes"), "Yes", "No"),
        GRB_Mapping = if_else(any(GRB_Mapping == "Yes"), "Yes", "No"),
        GWAS_Mapping = if_else(any(GWAS_Mapping == "Yes"), "Yes", "No"),
        Target_GENES = paste(sort(unique(unlist(map(Target_GENES, parse_genes)))), collapse = ", "),
        GWAS_MAPPED_TRAIT = paste(sort(unique(str_trim(GWAS_MAPPED_TRAIT))), collapse = "; "),
        .groups = "drop"
    ) %>%
    filter(Val_Mapping == "Yes") %>%
    arrange(GWAS_SNP)

# Write to outputs directory
write.csv(alsheik_sup_table, file.path(outputs, "alsheik2022_supplementary_table.csv"), row.names = FALSE)
write.csv(alsheik_sup_table_snps, file.path(outputs, "alsheik2022_supplementary_table_snps.csv"), row.names = FALSE)

# Drop the GRB and GWAS_GENES and get distinct rows
validation_df_trait_joined <- validation_df_trait_joined %>%
    select(-GRB_GENES, -GWAS_GENES) %>%
    distinct()

# Log the number of rows in validation_df_trait_joined with Val_Mapping "Yes" to log file
write(sprintf("Number of rows in which the validation_df SNP-trait has a match with either GWAS or GRB genes: %d", sum(validation_df_trait_joined$Val_Mapping == "Yes")), file = log_file, append = TRUE)
# Log the number of rows in validation_df_trait_joined with GRB_Mapping "Yes" to log file
write(sprintf("Number of rows in which the validation_df SNP-trait has a match with GRB genes: %d", sum(validation_df_trait_joined$GRB_Mapping == "Yes")), file = log_file, append = TRUE)
# Log the number of rows in validation_df_trait_joined with GWAS_Mapping "Yes" to log file
write(sprintf("Number of rows in which the validation_df SNP-trait has a match with GWAS genes: %d", sum(validation_df_trait_joined$GWAS_Mapping == "Yes")), file = log_file, append = TRUE)
write(sprintf("Number of rows in supplementary table (detailed SNP-trait-target): %d", nrow(alsheik_sup_table)), file = log_file, append = TRUE)
write(sprintf("Number of rows in supplementary SNP-level table: %d", nrow(alsheik_sup_table_snps)), file = log_file, append = TRUE)


# Calculate SNP-level counts for Venn diagram
grb_supported <- sum(alsheik_sup_table_snps$GRB_Mapping == "Yes")
gwas_supported <- sum(alsheik_sup_table_snps$GWAS_Mapping == "Yes")
both_supported <- sum(alsheik_sup_table_snps$GRB_Mapping == "Yes" & alsheik_sup_table_snps$GWAS_Mapping == "Yes")

# Draw Venn diagram
venn.plot2 <- draw.pairwise.venn(
    area1 = grb_supported,
    area2 = gwas_supported,
    cross.area = both_supported,
    category = c("GRB", "GWAS"),
    fill = c("red", "gray30"), 
    lty = "solid",
    col = c("black", "black"),
    lwd = 1,
    alpha = 0.7,
    cex = 0.7,
    cat.cex = 1,
    cat.pos = c(-20, 20),
    cat.dist = c(0.05, 0.05),
    scaled = TRUE,
    euler.d = TRUE,
    ext.text = FALSE,
    sep.dist = 0.1,
    rotation.degree = 0,
    height = 0.6,
    width = 1
)

# Save as PNG
png(filename = file.path(outputs, "alsheik2022_mapping_venn_GRB_GWAS.png"), width = 800, height = 800, res = 600)
grid.draw(venn.plot2)
dev.off()

# Save as SVG
svg(filename = file.path(outputs, "alsheik2022_mapping_venn_GRB_GWAS.svg"), width = 800/600, height = 800/600)
grid.draw(venn.plot2)
dev.off()

