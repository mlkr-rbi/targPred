# Build direct SNP-to-gene annotations for the Alsheik validated variants.
# All coordinate-based overlaps use the selected hg19 primary-assembly positions.

library(tidyverse)
library(GenomicRanges)

inputs <- "data/analysis/figure7/inputs"
outputs <- "data/analysis/figure7/outputs"
coord_fn <- file.path(outputs, "alsheik_validated_variant_coordinates.tsv")
gene_map_fn <- "data/analysis/figure6/outputs/genes_with_ensembl_ids.csv"
grbs_fn <- "data/processed/GRBs_with_targets.gr.rds"
abc_fn <- "data/analysis/figure6/inputs/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt"
gh_elements_fn <- "data/analysis/figure6/inputs/GeneHancer/GeneHancer_AnnotSV_hg19_v5.16.txt"
gh_associations_fn <- "data/analysis/figure6/inputs/GeneHancer/GeneHancer_AnnotSV_gene_association_scores_v5.16.txt"
gh_element_details_fn <- "data/analysis/figure6/inputs/GeneHancer/GeneHancer_AnnotSV_elements_v5.16.txt"
cs2g_dir <- file.path(inputs, "cS2G_UKBB")

dir.create(outputs, recursive = TRUE, showWarnings = FALSE)
log_fn <- file.path(outputs, "logs", "alsheik_method_links.log")
dir.create(dirname(log_fn), recursive = TRUE, showWarnings = FALSE)
logmsg <- function(...) cat(format(Sys.time()), ..., "\n", file = log_fn, append = TRUE)

required_files <- c(
    coord_fn, gene_map_fn, grbs_fn, abc_fn,
    gh_elements_fn, gh_associations_fn, gh_element_details_fn,
    file.path(cs2g_dir, "allsnps.txt.gz")
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
    stop("Required input file(s) missing: ", paste(missing_files, collapse = ", "))
}

for (chr in 1:22) {
    score_file <- file.path(cs2g_dir, paste0("cS2G.", chr, ".SGscore.gz"))
    if (!file.exists(score_file)) {
        stop("Missing cS2G chromosome score file: ", score_file)
    }
}

coord <- readr::read_tsv(coord_fn, show_col_types = FALSE) %>%
    mutate(
        alsheik_record_id = as.integer(alsheik_record_id),
        validated_rsid = tolower(as.character(validated_rsid)),
        chr_hg19 = as.character(chr_hg19),
        pos_hg19 = as.integer(pos_hg19),
        target_gene_original = as.character(`Target Gene`)
    )

if (anyDuplicated(coord$alsheik_record_id)) {
    stop("Coordinate table contains duplicate Alsheik record IDs.")
}

coords <- coord %>%
    filter(!is.na(chr_hg19), !is.na(pos_hg19)) %>%
    distinct(chr_hg19, pos_hg19) %>%
    mutate(
        variant_key = paste(chr_hg19, pos_hg19, sep = ":"),
        chr_hg19 = if_else(str_starts(chr_hg19, "chr"), chr_hg19, paste0("chr", chr_hg19))
    )
record_variant <- coord %>%
    filter(!is.na(chr_hg19), !is.na(pos_hg19)) %>%
    mutate(
        variant_key = paste0(
            if_else(str_starts(chr_hg19, "chr"), chr_hg19, paste0("chr", chr_hg19)),
            ":",
            pos_hg19
        )
    ) %>%
    select(alsheik_record_id, validated_rsid, variant_key)

variant_gr <- GRanges(
    seqnames = coords$chr_hg19,
    ranges = IRanges(start = coords$pos_hg19, end = coords$pos_hg19),
    variant_key = coords$variant_key
)

normalise_symbol <- function(x) {
    x <- str_trim(as.character(x))
    x[is.na(x) | x == ""] <- NA_character_
    str_to_upper(x)
}

gene_map_raw <- readr::read_csv(gene_map_fn, show_col_types = FALSE) %>%
    transmute(
        gene_symbol = as.character(hgnc_symbol),
        symbol_key = normalise_symbol(hgnc_symbol),
        ensembl_gene_id = as.character(ensembl_gene_id)
    ) %>%
    filter(!is.na(symbol_key), !is.na(ensembl_gene_id), ensembl_gene_id != "") %>%
    distinct()
gene_map <- gene_map_raw %>%
    group_by(symbol_key) %>%
    summarise(
        ensembl_gene_id = if (n_distinct(ensembl_gene_id) == 1L) dplyr::first(ensembl_gene_id) else NA_character_,
        .groups = "drop"
    )

map_gene_symbols <- function(x, symbol_col) {
    x %>%
        mutate(
            predicted_gene = as.character(.data[[symbol_col]]),
            symbol_key = normalise_symbol(.data[[symbol_col]])
        ) %>%
        left_join(
            gene_map %>% dplyr::rename(mapped_ensembl_gene_id = ensembl_gene_id),
            by = "symbol_key"
        ) %>%
        mutate(predicted_ensembl_id = coalesce(predicted_ensembl_id, mapped_ensembl_gene_id)) %>%
        select(-symbol_key, -mapped_ensembl_gene_id)
}

unknown_gene <- function(x) {
    x <- str_to_upper(str_trim(as.character(x)))
    is.na(x) | x == "" | x %in% c("NA", "N/A", "UNKNOWN", "UNCLEAR", "INTERGENIC", "NONE", "NULL", "-")
}

empty_link_table <- tibble(
    alsheik_record_id = integer(),
    validated_rsid = character(),
    method = character(),
    variant_chr_hg19 = character(),
    variant_pos_hg19 = integer(),
    predicted_gene = character(),
    predicted_ensembl_id = character(),
    dataset_variant_chr = character(),
    dataset_variant_pos = integer(),
    score = double(),
    score_type = character(),
    biosample = character(),
    element_id = character(),
    element_chr = character(),
    element_start = integer(),
    element_end = integer(),
    element_class = character(),
    element_score = double(),
    is_elite = character(),
    cS2G_variant_id = character(),
    empP = double(),
    p_adj = double(),
    grb_coords = character(),
    overlap_rule = character()
)

# Load GRB ranges once.
grbs <- readRDS(grbs_fn)
if (is.null(grbs$geneName) || is.null(grbs$ENSEMBLGeneID)) {
    stop("GRB object is missing geneName or ENSEMBLGeneID metadata.")
}

target_pairs <- map_dfr(seq_along(grbs), function(i) {
    symbols <- str_trim(str_split(as.character(grbs$geneName[i]), ",", simplify = FALSE)[[1]])
    ensgs <- str_trim(str_split(as.character(grbs$ENSEMBLGeneID[i]), ",", simplify = FALSE)[[1]])
    if (length(symbols) != length(ensgs)) {
        stop("GRB target symbols and Ensembl IDs differ in length at GRB ", i)
    }
    tibble(
        grb_id = i,
        predicted_gene = symbols,
        predicted_ensembl_id = ensgs,
        grb_coords = paste0(seqnames(grbs[i]), ":", start(grbs[i]), "-", end(grbs[i]))
    )
}) %>%
    filter(!unknown_gene(predicted_gene), !unknown_gene(predicted_ensembl_id)) %>%
    distinct()

snp_grb_ov <- findOverlaps(variant_gr, grbs, ignore.strand = TRUE)
variant_grb <- tibble(
    variant_key = variant_gr$variant_key[queryHits(snp_grb_ov)],
    grb_id = subjectHits(snp_grb_ov)
) %>%
    distinct()
logmsg("Validated variant coordinates: ", nrow(coords),
       "; variants overlapping GRBs: ", n_distinct(variant_grb$variant_key))

make_method_links <- function(x) {
    if (!nrow(x)) return(tibble())
    x %>%
        left_join(
            record_variant,
            by = "variant_key",
            relationship = "many-to-many"
        ) %>%
        transmute(
            alsheik_record_id,
            validated_rsid,
            method,
            variant_chr_hg19 = str_extract(variant_key, "^[^:]+"),
            variant_pos_hg19 = as.integer(str_extract(variant_key, "(?<=:)[0-9]+$")),
            predicted_gene,
            predicted_ensembl_id,
            dataset_variant_chr,
            dataset_variant_pos,
            score,
            score_type,
            biosample,
            element_id,
            element_chr,
            element_start,
            element_end,
            element_class,
            element_score,
            is_elite,
            cS2G_variant_id,
            empP,
            p_adj,
            grb_coords,
            overlap_rule
        ) %>%
        filter(!is.na(alsheik_record_id), !unknown_gene(predicted_gene)) %>%
        distinct()
}

## targPred: all annotated target genes for directly overlapped GRBs.
targpred <- variant_grb %>%
    inner_join(
        target_pairs,
        by = "grb_id",
        relationship = "many-to-many"
    ) %>%
    transmute(
        variant_key,
        method = "targPred",
        predicted_gene,
        predicted_ensembl_id,
        dataset_variant_chr = NA_character_,
        dataset_variant_pos = NA_integer_,
        score = NA_real_,
        score_type = "binary_link",
        biosample = NA_character_,
        element_id = NA_character_,
        element_chr = NA_character_,
        element_start = NA_integer_,
        element_end = NA_integer_,
        element_class = NA_character_,
        element_score = NA_real_,
        is_elite = NA_character_,
        cS2G_variant_id = NA_character_,
        empP = NA_real_,
        p_adj = NA_real_,
        grb_coords,
        overlap_rule = "validated SNP directly overlaps GRB; use all annotated GRB targets"
    )

target_links <- make_method_links(targpred)
if (!nrow(target_links)) target_links <- empty_link_table
logmsg("targPred links: ", nrow(target_links))

## ABC: the supplied Nasser et al. table is hg19 BED-like (0-based, half-open).
## Convert starts to 1-based inclusive coordinates before overlap. Keep all biosamples/classes.
abc_parts <- list()
abc_callback <- readr::DataFrameCallback$new(function(chunk, pos) {
    start0 <- suppressWarnings(as.integer(chunk$start))
    end0 <- suppressWarnings(as.integer(chunk$end))
    valid <- !is.na(start0) & !is.na(end0) & start0 >= 0L & end0 > start0 &
        !is.na(chunk$chr) & !is.na(chunk$TargetGene)
    if (!any(valid)) return(invisible(NULL))
    chunk <- chunk[valid, , drop = FALSE]
    start0 <- start0[valid]
    end0 <- end0[valid]
    chr <- if_else(str_starts(chunk$chr, "chr"), chunk$chr, paste0("chr", chunk$chr))
    abc_gr <- GRanges(
        seqnames = chr,
        ranges = IRanges(start = start0 + 1L, end = end0),
        source_row = seq_len(nrow(chunk))
    )
    ov <- findOverlaps(variant_gr, abc_gr, ignore.strand = TRUE)
    if (length(ov)) {
        qi <- queryHits(ov)
        si <- subjectHits(ov)
        abc_parts[[length(abc_parts) + 1L]] <<- tibble(
            variant_key = variant_gr$variant_key[qi],
            predicted_gene = as.character(chunk$TargetGene[si]),
            predicted_ensembl_id = NA_character_,
            dataset_variant_chr = NA_character_,
            dataset_variant_pos = NA_integer_,
            score = suppressWarnings(as.numeric(chunk$ABC.Score[si])),
            score_type = "ABC.Score",
            biosample = as.character(chunk$CellType[si]),
            element_id = as.character(chunk$name[si]),
            element_chr = as.character(seqnames(abc_gr)[si]),
            element_start = start(abc_gr)[si],
            element_end = end(abc_gr)[si],
            element_class = as.character(chunk$class[si]),
            element_score = NA_real_,
            is_elite = NA_character_,
            cS2G_variant_id = NA_character_,
            empP = NA_real_,
            p_adj = NA_real_,
            grb_coords = NA_character_,
            overlap_rule = "validated SNP overlaps ABC enhancer; source BED start converted 0-based to 1-based"
        )
    }
    invisible(NULL)
})
readr::read_tsv_chunked(
    abc_fn,
    callback = abc_callback,
    chunk_size = 200000L,
    col_types = readr::cols(.default = readr::col_character()),
    progress = TRUE
)
abc_raw_links <- bind_rows(abc_parts)
abc_links <- if (nrow(abc_raw_links)) {
    abc_raw_links %>%
        map_gene_symbols("predicted_gene") %>%
        mutate(method = "ABC") %>%
        make_method_links() %>%
        distinct()
} else {
    empty_link_table
}
logmsg("ABC SNP-element-gene links: ", nrow(abc_links))
rm(abc_parts, abc_raw_links)
gc()

## GeneHancer: use hg19 AnnotSV element coordinates and retain supplied combined scores.
gh_elements <- readr::read_tsv(gh_elements_fn, show_col_types = FALSE) %>%
    transmute(
        chromosome = as.character(chromosome),
        start = as.integer(start),
        end = as.integer(end),
        GHid = as.character(GHid)
    ) %>%
    filter(!is.na(chromosome), !is.na(start), !is.na(end), end >= start)
gh_gr <- GRanges(
    seqnames = gh_elements$chromosome,
    ranges = IRanges(start = gh_elements$start, end = gh_elements$end),
    GHid = gh_elements$GHid
)
gh_ov <- findOverlaps(variant_gr, gh_gr, ignore.strand = TRUE)
gh_element_hits <- tibble(
    variant_key = variant_gr$variant_key[queryHits(gh_ov)],
    GHid = gh_gr$GHid[subjectHits(gh_ov)],
    element_chr = as.character(seqnames(gh_gr)[subjectHits(gh_ov)]),
    element_start = start(gh_gr)[subjectHits(gh_ov)],
    element_end = end(gh_gr)[subjectHits(gh_ov)]
) %>%
    distinct()

gh_associations <- readr::read_tsv(gh_associations_fn, show_col_types = FALSE) %>%
    transmute(
        GHid = as.character(GHid),
        predicted_gene = as.character(symbol),
        score = as.numeric(combined_score),
        is_elite = as.character(is_elite)
    ) %>%
    filter(!is.na(score), score > 250) %>%
    semi_join(gh_element_hits %>% distinct(GHid), by = "GHid")

gh_element_details <- readr::read_tsv(gh_element_details_fn, show_col_types = FALSE) %>%
    transmute(
        GHid = as.character(GHid),
        element_class = as.character(regulatory_element_type),
        element_score = suppressWarnings(as.numeric(enhancer_score))
    ) %>%
    distinct()

gh_links <- gh_element_hits %>%
    inner_join(
        gh_associations,
        by = "GHid",
        relationship = "many-to-many"
    ) %>%
    left_join(gh_element_details, by = "GHid") %>%
    transmute(
        variant_key,
        predicted_gene,
        predicted_ensembl_id = NA_character_,
        dataset_variant_chr = NA_character_,
        dataset_variant_pos = NA_integer_,
        score,
        score_type = "GeneHancer combined_score",
        biosample = NA_character_,
        element_id = GHid,
        element_chr,
        element_start,
        element_end,
        element_class,
        element_score,
        is_elite,
        cS2G_variant_id = NA_character_,
        empP = NA_real_,
        p_adj = NA_real_,
        grb_coords = NA_character_,
        overlap_rule = "validated SNP overlaps hg19 GeneHancer element; combined_score > 250"
    ) %>%
    map_gene_symbols("predicted_gene") %>%
    mutate(method = "GeneHancer") %>%
    make_method_links() %>%
    distinct()
if (!nrow(gh_links)) gh_links <- empty_link_table
logmsg("GeneHancer SNP-element-gene links: ", nrow(gh_links))

## cS2G UKBB: use the exact validated rsID in allsnps.txt.gz to locate its score-file
## coordinate, then match the same coordinate to the chromosome-specific S2G links.
validated_rsids <- sort(unique(stats::na.omit(coord$validated_rsid)))
allsnps_fn <- file.path(cs2g_dir, "allsnps.txt.gz")
con <- gzfile(allsnps_fn, open = "rt")
index_parts <- list()
repeat {
    lines <- readLines(con, n = 400000L, warn = FALSE)
    if (!length(lines)) break
    fields <- str_split_fixed(str_trim(lines), "\\s+", 3)
    keep <- tolower(fields[, 1]) %in% validated_rsids
    if (any(keep)) {
        index_parts[[length(index_parts) + 1L]] <- tibble(
            validated_rsid = tolower(fields[keep, 1]),
            cS2G_chr = fields[keep, 2],
            cS2G_pos = suppressWarnings(as.integer(fields[keep, 3]))
        )
    }
}
close(con)
cs2g_index <- bind_rows(index_parts) %>%
    mutate(
        cS2G_chr = str_remove(cS2G_chr, regex("^chr", ignore_case = TRUE)),
        primary_chromosome = str_detect(
            cS2G_chr, "^(?:[1-9]|1[0-9]|2[0-2])$"
        )
    ) %>%
    filter(primary_chromosome, !is.na(cS2G_pos)) %>%
    distinct(validated_rsid, cS2G_chr, cS2G_pos)
rm(index_parts)
logmsg("Validated RSIDs in cS2G UKBB allsnps index: ", n_distinct(cs2g_index$validated_rsid))
cs2g_index_summary <- cs2g_index %>%
    group_by(validated_rsid) %>%
    summarise(
        cS2G_index_n_positions = n(),
        cS2G_index_positions = paste(
            sort(unique(paste0("chr", cS2G_chr, ":", cS2G_pos))),
            collapse = ";"
        ),
        .groups = "drop"
    )

cs2g_parts <- list()
for (chr in 1:22) {
    index_chr <- cs2g_index %>%
        filter(cS2G_chr == as.character(chr)) %>%
        distinct(cS2G_pos)
    if (!nrow(index_chr)) next
    score_file <- file.path(cs2g_dir, paste0("cS2G.", chr, ".SGscore.gz"))
    scores <- readr::read_tsv(
        score_file,
        col_types = readr::cols(.default = readr::col_character()),
        show_col_types = FALSE
    )
    if (!all(c("SNP", "GENE", "cS2G") %in% names(scores))) {
        stop("Unexpected cS2G columns in ", score_file)
    }
    score_pos <- str_match(scores$SNP, "^(?:chr)?([^:]+):([0-9]+)_")
    scores <- scores %>%
        mutate(
            cS2G_chr = score_pos[, 2],
            cS2G_pos = suppressWarnings(as.integer(score_pos[, 3])),
            score = suppressWarnings(as.numeric(cS2G))
        ) %>%
        filter(cS2G_chr == as.character(chr), cS2G_pos %in% index_chr$cS2G_pos) %>%
        inner_join(
            cs2g_index %>% filter(cS2G_chr == as.character(chr)),
            by = c("cS2G_chr", "cS2G_pos")
        )
    if (nrow(scores)) {
        cs2g_parts[[length(cs2g_parts) + 1L]] <- scores %>%
            transmute(
                validated_rsid,
                variant_key = NA_character_,
                predicted_gene = as.character(GENE),
                predicted_ensembl_id = NA_character_,
                dataset_variant_chr = paste0("chr", cS2G_chr),
                dataset_variant_pos = cS2G_pos,
                score,
                score_type = "cS2G",
                biosample = NA_character_,
                element_id = NA_character_,
                element_chr = NA_character_,
                element_start = NA_integer_,
                element_end = NA_integer_,
                element_class = NA_character_,
                element_score = NA_real_,
                is_elite = NA_character_,
                cS2G_variant_id = as.character(SNP),
                empP = NA_real_,
                p_adj = NA_real_,
                grb_coords = NA_character_,
                overlap_rule = "validated rsID found in cS2G UKBB allsnps index; joined to score row by indexed coordinate"
            )
    }
    rm(scores)
    gc()
}
cs2g_raw_links <- if (length(cs2g_parts)) bind_rows(cs2g_parts) else tibble(
    validated_rsid = character(),
    predicted_gene = character(),
    predicted_ensembl_id = character(),
    dataset_variant_chr = character(),
    dataset_variant_pos = integer(),
    score = numeric(),
    score_type = character(),
    biosample = character(),
    element_id = character(),
    element_chr = character(),
    element_start = integer(),
    element_end = integer(),
    element_class = character(),
    element_score = numeric(),
    is_elite = character(),
    cS2G_variant_id = character(),
    empP = numeric(),
    p_adj = numeric(),
    grb_coords = character(),
    overlap_rule = character()
)
cs2g_links <- cs2g_raw_links %>%
    left_join(
        coord %>% select(alsheik_record_id, validated_rsid, chr_hg19, pos_hg19),
        by = "validated_rsid"
    ) %>%
    map_gene_symbols("predicted_gene") %>%
    transmute(
        alsheik_record_id,
        validated_rsid,
        method = "cS2G",
        variant_chr_hg19 = chr_hg19,
        variant_pos_hg19 = pos_hg19,
        predicted_gene,
        predicted_ensembl_id,
        dataset_variant_chr,
        dataset_variant_pos,
        score,
        score_type,
        biosample,
        element_id,
        element_chr,
        element_start,
        element_end,
        element_class,
        element_score,
        is_elite,
        cS2G_variant_id,
        empP,
        p_adj,
        grb_coords,
        overlap_rule
    ) %>%
    filter(!is.na(alsheik_record_id), !unknown_gene(predicted_gene)) %>%
    distinct()
if (!nrow(cs2g_links)) cs2g_links <- empty_link_table
logmsg("cS2G SNP-gene score links: ", nrow(cs2g_links))

cs2g_coordinate_qc <- coord %>%
    select(
        alsheik_record_id, validated_rsid, chr_hg19, pos_hg19,
        coordinate_check
    ) %>%
    left_join(cs2g_index_summary, by = "validated_rsid") %>%
    mutate(
        cS2G_index_n_positions = replace_na(cS2G_index_n_positions, 0L),
        cS2G_coordinate_check = case_when(
            cS2G_index_n_positions == 0L ~ "variant_not_in_cS2G_index",
            is.na(chr_hg19) | is.na(pos_hg19) ~ "hg19_coordinate_unresolved",
            str_detect(
                paste0(";", cS2G_index_positions, ";"),
                fixed(paste0(";", chr_hg19, ":", pos_hg19, ";"))
            ) ~ "exact_primary_coordinate_match",
            str_detect(
                cS2G_index_positions,
                fixed(paste0(chr_hg19, ":"))
            ) ~ "same_chromosome_position_differs",
            TRUE ~ "cS2G_index_chromosome_differs"
        )
    )
readr::write_tsv(
    cs2g_coordinate_qc,
    file.path(outputs, "alsheik_cS2G_variant_coordinate_qc.tsv"),
    na = ""
)

all_links <- bind_rows(target_links, abc_links, gh_links, cs2g_links) %>%
    arrange(alsheik_record_id, method, predicted_gene, biosample, element_id)
all_links_fn <- file.path(outputs, "alsheik_method_gene_annotations.tsv")
readr::write_tsv(all_links, all_links_fn, na = "")

for (method_name in c("targPred", "ABC", "GeneHancer", "cS2G")) {
    filename <- paste0("alsheik_", str_replace_all(str_to_lower(method_name), "[^a-z0-9]+", "_"), "_links.tsv")
    readr::write_tsv(filter(all_links, method == method_name), file.path(outputs, filename), na = "")
}

## Per-record coverage distinguishes missing coordinates, absent cS2G variants,
## and variants with no gene link.
cs2g_index_status <- coord %>%
    transmute(
        alsheik_record_id,
        validated_rsid,
        cS2G_index_present = validated_rsid %in% cs2g_index$validated_rsid
    ) %>%
    left_join(
        cs2g_coordinate_qc %>%
            select(alsheik_record_id, cS2G_coordinate_check),
        by = "alsheik_record_id"
    )
link_counts <- all_links %>%
    count(alsheik_record_id, method, name = "n_gene_link_rows")
grb_counts <- record_variant %>%
    inner_join(variant_grb %>% count(variant_key, name = "n_overlapping_grbs"), by = "variant_key") %>%
    group_by(alsheik_record_id) %>%
    summarise(n_overlapping_grbs = max(n_overlapping_grbs), .groups = "drop")
coverage <- tidyr::crossing(
    coord %>% select(alsheik_record_id, coordinate_check, chr_hg19, pos_hg19, validated_rsid),
    method = c("targPred", "ABC", "GeneHancer", "cS2G")
) %>%
    left_join(link_counts, by = c("alsheik_record_id", "method")) %>%
    left_join(grb_counts, by = "alsheik_record_id") %>%
    left_join(cs2g_index_status %>% select(alsheik_record_id, cS2G_index_present, cS2G_coordinate_check), by = "alsheik_record_id") %>%
    mutate(
        n_gene_link_rows = replace_na(n_gene_link_rows, 0L),
        n_overlapping_grbs = replace_na(n_overlapping_grbs, 0L),
        method_status = case_when(
            method == "cS2G" & is.na(validated_rsid) ~ "invalid_or_missing_validated_rsid",
            method == "cS2G" & !cS2G_index_present ~ "variant_not_in_cS2G_index",
            method == "cS2G" & cS2G_index_present & n_gene_link_rows == 0L ~ "variant_in_index_no_gene_link",
            method == "cS2G" & n_gene_link_rows > 0L ~ "gene_link_recovered",
            str_starts(method, "targPred") & (is.na(chr_hg19) | is.na(pos_hg19)) ~ "coordinate_unresolved",
            str_starts(method, "targPred") & n_overlapping_grbs == 0L ~ "variant_outside_GRB",
            str_starts(method, "targPred") & n_gene_link_rows == 0L ~ "no_gene_link_in_overlapped_GRB",
            str_starts(method, "targPred") ~ "gene_link_recovered",
            is.na(chr_hg19) | is.na(pos_hg19) ~ "coordinate_unresolved",
            n_gene_link_rows > 0L ~ "gene_link_recovered",
            TRUE ~ "no_gene_link_at_variant"
        )
    ) %>%
    select(-cS2G_index_present)
coverage_fn <- file.path(outputs, "alsheik_method_coverage.tsv")
readr::write_tsv(coverage, coverage_fn, na = "")
coverage_summary <- coverage %>%
    count(method, method_status, name = "records") %>%
    arrange(method, method_status)
readr::write_tsv(coverage_summary, file.path(outputs, "alsheik_method_coverage_summary.tsv"), na = "")

message("Method annotations written: ", all_links_fn)
message("Coverage table written: ", coverage_fn)
logmsg("Finished method link construction.")
