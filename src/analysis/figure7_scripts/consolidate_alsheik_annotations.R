# Produce a full method-gene annotation table and one-row-per-source-record summary.

library(tidyverse)

inputs <- "data/analysis/figure7/inputs"
outputs <- "data/analysis/figure7/outputs"
coord_fn <- file.path(outputs, "alsheik_validated_variant_coordinates.tsv")
links_fn <- file.path(outputs, "alsheik_method_gene_annotations.tsv")
coverage_fn <- file.path(outputs, "alsheik_method_coverage.tsv")
gene_map_fn <- "data/analysis/figure6/outputs/genes_with_ensembl_ids.csv"

required_files <- c(coord_fn, links_fn, coverage_fn, gene_map_fn)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
    stop("Required input file(s) missing: ", paste(missing_files, collapse = ", "))
}

coord <- readr::read_tsv(coord_fn, show_col_types = FALSE) %>%
    mutate(
        alsheik_record_id = as.integer(alsheik_record_id),
        target_gene_original = as.character(`Target Gene`),
        target_symbol_key = str_to_upper(str_trim(as.character(`Target Gene`))),
        chr_hg19 = as.character(chr_hg19),
        pos_hg19 = as.integer(pos_hg19)
    )
links <- readr::read_tsv(links_fn, show_col_types = FALSE) %>%
    mutate(
        alsheik_record_id = as.integer(alsheik_record_id),
        predicted_gene = as.character(predicted_gene),
        predicted_ensembl_id = as.character(predicted_ensembl_id),
        predicted_symbol_key = str_to_upper(str_trim(as.character(predicted_gene)))
    )
grb_overlap_status <- readr::read_tsv(coverage_fn, show_col_types = FALSE) %>%
    filter(method == "ABC") %>%
    select(alsheik_record_id, n_overlapping_grbs) %>%
    distinct() %>%
    mutate(grb_overlap_eligible = if_else(n_overlapping_grbs > 0L, "Yes", "No"))

methods <- c("targPred", "ABC", "GeneHancer", "cS2G")

gene_map <- readr::read_csv(gene_map_fn, show_col_types = FALSE) %>%
    transmute(
        symbol_key = str_to_upper(str_trim(as.character(hgnc_symbol))),
        ensembl_gene_id = as.character(ensembl_gene_id)
    ) %>%
    filter(!is.na(symbol_key), symbol_key != "", !is.na(ensembl_gene_id), ensembl_gene_id != "") %>%
    distinct() %>%
    group_by(symbol_key) %>%
    summarise(
        ensembl_gene_id = if (n_distinct(ensembl_gene_id) == 1L) dplyr::first(ensembl_gene_id) else NA_character_,
        .groups = "drop"
    )

coord <- coord %>%
    left_join(grb_overlap_status, by = "alsheik_record_id") %>%
    left_join(
        gene_map %>% dplyr::rename(target_ensembl_id = ensembl_gene_id),
        by = c("target_symbol_key" = "symbol_key")
    ) %>%
    mutate(
        target_gene_mapping_status = case_when(
            is.na(target_symbol_key) | target_symbol_key %in% c("", "NA", "N/A", "UNCLEAR", "UNKNOWN", "-") ~ "unresolved_target_gene",
            !is.na(target_ensembl_id) ~ "mapped_by_symbol",
            TRUE ~ "symbol_not_mapped"
        )
    )

is_target_match <- function(target_symbol, target_id, predicted_symbol, predicted_id) {
    if (!is.na(target_id) && nzchar(target_id) && !is.na(predicted_id) && nzchar(predicted_id)) {
        target_id <- str_remove(target_id, "\\.[0-9]+$")
        predicted_id <- str_remove(predicted_id, "\\.[0-9]+$")
        return(target_id == predicted_id)
    }
    !is.na(target_symbol) && nzchar(target_symbol) &&
        !target_symbol %in% c("NA", "N/A", "UNCLEAR", "UNKNOWN", "-") &&
        !is.na(predicted_symbol) && nzchar(predicted_symbol) &&
        target_symbol == predicted_symbol
}

if (nrow(links)) {
    links <- links %>%
        left_join(
            coord %>%
                select(alsheik_record_id, target_symbol_key, target_ensembl_id),
            by = "alsheik_record_id"
        ) %>%
        mutate(
            target_gene_recovered = purrr::pmap_chr(
                list(target_symbol_key, target_ensembl_id, predicted_symbol_key, predicted_ensembl_id),
                function(ts, tid, ps, pid) {
                    if (is_target_match(ts, tid, ps, pid)) "Yes" else "No"
                }
            )
        )
} else {
    links$target_gene_recovered <- character()
}

full_table <- links %>%
    select(-any_of(c(
        "target_symbol_key", "target_ensembl_id", "predicted_symbol_key"
    ))) %>%
    left_join(
        coord %>% select(-target_symbol_key, -target_ensembl_id),
        by = "alsheik_record_id",
        suffix = c("", "_source")
    ) %>%
    arrange(alsheik_record_id, factor(method, levels = methods), predicted_gene, biosample, element_id)
full_fn <- file.path(outputs, "alsheik_method_gene_annotations_full.tsv")
readr::write_tsv(full_table, full_fn, na = "")

record_methods <- tidyr::crossing(
    tibble(alsheik_record_id = coord$alsheik_record_id),
    method = methods
)
if (nrow(links)) {
    collapsed <- links %>%
        group_by(alsheik_record_id, method) %>%
        summarise(
            genes = paste(sort(unique(stats::na.omit(predicted_gene))), collapse = "; "),
            target_recovered = if_else(any(target_gene_recovered == "Yes"), "Yes", "No"),
            .groups = "drop"
        )
} else {
    collapsed <- tibble(
        alsheik_record_id = integer(),
        method = character(),
        genes = character(),
        target_recovered = character()
    )
}
summary_long <- record_methods %>%
    left_join(collapsed, by = c("alsheik_record_id", "method")) %>%
    mutate(
        genes = replace_na(genes, ""),
        target_recovered = replace_na(target_recovered, "No")
    )

gene_columns <- summary_long %>%
    select(alsheik_record_id, method, genes) %>%
    pivot_wider(names_from = method, values_from = genes, names_glue = "{method}_genes")
recovery_columns <- summary_long %>%
    select(alsheik_record_id, method, target_recovered) %>%
    pivot_wider(
        names_from = method,
        values_from = target_recovered,
        names_glue = "{method}_target_recovered"
    )
summary_table <- coord %>%
    left_join(gene_columns, by = "alsheik_record_id") %>%
    left_join(recovery_columns, by = "alsheik_record_id") %>%
    arrange(alsheik_record_id)
summary_fn <- file.path(outputs, "alsheik_annotations_by_record.tsv")
readr::write_tsv(summary_table, summary_fn, na = "")

message("Detailed gene-level table: ", full_fn, " (", nrow(full_table), " rows)")
message("One-row-per-record summary: ", summary_fn, " (", nrow(summary_table), " rows)")
