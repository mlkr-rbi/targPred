# Fig. 5A, step 2: map ClinVar diseases (CLNDISDB) to the ontology IDs of loci_in_GRBs.df.csv, directly and via
# efo_mappings.csv; writes clinvar_gene_disease_mappings.csv. Needs the TSV from coding_variant_download_clinvar.sh.
#   cd <project_dir> && Rscript src/analysis/figure5_scripts/coding_variant_processing.R
# Libraries

library(stringr)
library(dplyr)
# library(vcfR)
library(tidyr)



# Specify input and output directories
inputs <- "data/analysis/figure5/inputs"
outputs <- "data/analysis/figure5/outputs"
dir.create(outputs, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(outputs, "analysis_log.txt")

# Add a bit title to log file 
write(sprintf("### Coding variant processing log ###"), file = log_file, append = TRUE)

# Load the ClinVar data
clinvar_file <- file.path(inputs, "clinvar_20260309_annotated_filtered.tsv")
clnv <- read.delim(clinvar_file, header = TRUE, stringsAsFactors = FALSE)
# load the column names from the separate file
column_names_file <- file.path(inputs, "clinvar_20260309_annotated_filtered_columns.txt")
column_names <- strsplit(readLines(column_names_file), "\t")[[1]]
colnames(clnv) <- column_names

# Load efo_mappings for later use
efo_mappings <- read.csv("data/processed/efo_mappings.csv", stringsAsFactors = FALSE)

# Load loci_in_GRBs.df 
loci_in_GRBs.df <- read.csv(file.path("data","processed","loci_in_GRBs.df.csv"), stringsAsFactors = FALSE)

# Note the dimnensions of the loaded data frame to log
write(sprintf("Loaded ClinVar data with dimensions: %d rows and %d columns", nrow(clnv), ncol(clnv)), file = log_file, append = TRUE)   


clnv <- clnv %>%
    tidyr::separate_rows(CLNDN, CLNDISDB, sep = "\\|") %>%
    mutate(CLNDN = tolower(CLNDN)) %>%
    dplyr::filter(!is.element(CLNDN, c("not_specified", "not_provided")) & CLNDISDB != ".")


write(sprintf("ClinVar dims after separating traits rows with multiple traits and filtering rows without specified diseases names: %d rows, %d columns", nrow(clnv), ncol(clnv)), file = log_file, append = TRUE)


# Modify loci_in_grb to add column with Ontology_ID extracted from MAPPED_TRAIT_URI
loci_in_GRBs.df <- loci_in_GRBs.df %>%
    # Remove study name
    # select(-STUDY) %>%
    mutate(Ontology_ID = str_replace(str_extract(MAPPED_TRAIT_URI, "[^/]+$"), "_", ":"))


# First check if there are direct mappings between loci_in_GRBs.df$Ontology_ID and some of the mappings from CLNDISDB in clnv


# Chcek if loci_in_GRBs.df$Ontology_ID string appears in any row of CLNDISDB column in clnv, and if so add it to a new column in clnv called "Direct_Mapping"
gwas_ontologies <- unique(loci_in_GRBs.df$Ontology_ID)

# Paste number of unique ontologies to log
write(sprintf("Number of unique ontologies in loci_in_GRBs.df: %d", length(gwas_ontologies)), file = log_file, append = TRUE)

# check which ontologies appear in gwas_ontologies 
gwas_ontologies_db <- (str_split(gwas_ontologies, ":", simplify = TRUE)[,1] )

# Parse CLNDISDB to extract the ontology prefix and select MONDO, EFO, OBA, Orphanet and HP  IDs into separate columns each
clnv <- clnv %>%
  mutate(CLNDISDB = str_replace_all(CLNDISDB, "(\\w+:)\\1+", "\\1")) %>% # clean up repeated prefixes
  mutate(
    MONDO_ID = str_extract(CLNDISDB, "MONDO:[A-Za-z0-9:_]+"),
    EFO_ID = str_extract(CLNDISDB, "EFO:[A-Za-z0-9:_]+"),
    OBA_ID = str_extract(CLNDISDB, "OBA:[A-Za-z0-9:_]+"),
    Orphanet_ID = str_extract(CLNDISDB, "Orphanet:[A-Za-z0-9:_]+"),
    HP_ID = str_extract(CLNDISDB, "HP:[A-Za-z0-9:_]+|Human_Phenotype_Ontology:HP:[A-Za-z0-9:_]+")
  )

# Create a new column "Direct_Mapping" in clnv that checks if any of the extracted ontology IDs (MONDO_ID, EFO_ID, OBA_ID, Orphanet_ID, HP_ID) match any of the gwas_ontologies
clnv <- clnv %>%
  mutate(Direct_Mapping = ifelse(MONDO_ID %in% gwas_ontologies, MONDO_ID,
                          ifelse(EFO_ID %in% gwas_ontologies, EFO_ID,
                          ifelse(OBA_ID %in% gwas_ontologies, OBA_ID,
                          ifelse(Orphanet_ID %in% gwas_ontologies, Orphanet_ID,
                          ifelse(HP_ID %in% gwas_ontologies, HP_ID, NA))))))



# Number of gene to diseease mappings in general
num_gene_disease_mappings <- sum(!is.na(unique(select(clnv, GENEINFO, CLNDN))$CLNDN))
write(sprintf("Number of gene-disease mappings in clinvar: %d", num_gene_disease_mappings), file = log_file, append = TRUE)

# Check how many direct mappings for genes we have
num_direct_mappings <- sum(!is.na(unique(select(clnv, Direct_Mapping,GENEINFO))$Direct_Mapping))
write(sprintf("Number of direct mappings found between CLNDISDB and loci_in_GRBs.df: %d", num_direct_mappings), file = log_file, append = TRUE)

# Number of traits in clnv with direct mappings
num_traits_with_direct_mappings <- length(unique(select(clnv %>% filter(!is.na(Direct_Mapping)), CLNDN)$CLNDN))
write(sprintf("Number of unique traits in clinvar with direct mappings to loci_in_GRBs.df: %d", num_traits_with_direct_mappings), file = log_file, append = TRUE)

# Join clnv with efo_mappings by joining MONDO_ID with id2 and store it to column "Mapped_EFO_ID", and then check if Mapped_EFO_ID matches any of the gwas_ontologies, and if so add it to a new column in clnv called "EFO_Mapping"
clnv <- clnv %>%
    left_join(efo_mappings %>% filter(!is.na(id2)) %>% select(id2, id1), by = c("MONDO_ID" = "id2")) %>%
    rename(Mapped_EFO_ID = id1) 

# Final_ID - If there are both Direct_Mapping and Mapped_EFO_ID, keep the Mapped_EFO_ID, otherwise keep the one that is not NA
clnv <- clnv %>%
    mutate(Final_ID = ifelse(!is.na(Mapped_EFO_ID), Mapped_EFO_ID, Direct_Mapping))

# Drop intermediate columns
clnv <- clnv %>%
    select(-c(MONDO_ID, EFO_ID, OBA_ID, Orphanet_ID, HP_ID, Direct_Mapping, Mapped_EFO_ID))

# Check how many mappings we have in total after adding EFO mappings
num_total_mappings <- sum(!is.na(unique(select(clnv, Final_ID, GENEINFO))$Final_ID))
write(sprintf("Number of total mappings found between CLNDISDB and loci_in_GRBs.df after adding EFO mappings: %d", num_total_mappings), file = log_file, append = TRUE)

# Check how many unique traits in clnv have mappings after adding EFO mappings
num_traits_with_mappings <- length(unique(select(clnv %>% filter(!is.na(Final_ID)), CLNDN)$CLNDN))
write(sprintf("Number of unique traits in clinvar with mappings to loci_in_GRBs.df after adding EFO mappings: %d", num_traits_with_mappings), file = log_file, append = TRUE)

# Modify GENEINFO "GALE:2582"    to just "GALE"
clnv <- clnv %>%
    mutate(GENEINFO = str_replace(GENEINFO, ":\\d+", ""))


# Extract GENEINFO, CLNDN and Final_ID uniqe combinations into a new data frame called clnv_mapped
clnv_mapped <- clnv %>%
    select(GENEINFO, CLNDN, Final_ID) %>%
    distinct()

# Check how many unique gene-disease-ontology combinations we have in clnv_mapped
num_unique_combinations <- nrow(clnv_mapped)
write(sprintf("Sanity check:Number of unique gene-disease-ontology combinations in clnv_mapped: %d", num_unique_combinations), file = log_file, append = TRUE)

# Filter out rows in clnv_mapped where Final_ID is NA, and count how many rows are left
clnv_mapped_filtered <- clnv_mapped %>%
    filter(!is.na(Final_ID))

num_mapped_combinations <- nrow(clnv_mapped_filtered)
write(sprintf("Sanity check:Number of gene-disease-ontology combinations in clnv_mapped after filtering out NA Final_ID: %d", num_mapped_combinations), file = log_file, append = TRUE)


# Save full clnv with mappings to outputs for later use
write.csv(clnv, file.path(outputs, "clinvar_mapped_to_EFO.csv"), row.names = FALSE)

# Write the clnv_mapped_filtered to outputs as "clinvar_gene_disease_ontology_mappings.csv"
write.csv(clnv_mapped_filtered, file.path(outputs, "clinvar_gene_disease_mappings.csv"), row.names = FALSE)