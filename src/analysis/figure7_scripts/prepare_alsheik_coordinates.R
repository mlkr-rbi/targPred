# Prepare Alsheik validated-variant coordinates for later hg19 overlap analyses.
#
# Input provenance:
# - Alsheikh2022_309_GWAS.xlsx is copied from
#   data/analysis/validation/inputs/Alsheikh2022_309_GWAS.xlsx.
# - hg38ToHg19.over.chain is copied from
#   data/analysis/validation/inputs/hg38ToHg19.over.chain. The chain was originally
#   obtained from https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz.
# - GWAS_SNPs_mart_result.csv is copied from data/inputs/GWAS_SNPs_mart_result.csv.
#   It contains existing GRCh37 RSID coordinates used as an offline cross-check.
#
# The validated variant (not GWAS_SNP, the LD proxy) is the variant used here.
# Workbook coordinates are treated as 1-based hg38 single-base positions.

library(tidyverse)
library(readxl)
library(GenomicRanges)
library(rtracklayer)

inputs <- "data/analysis/figure7/inputs"
outputs <- "data/analysis/figure7/outputs"
workbook_fn <- file.path(inputs, "Alsheikh2022_309_GWAS.xlsx")
chain_fn <- file.path(inputs, "hg38ToHg19.over.chain")
cached_rsid_fn <- file.path(inputs, "GWAS_SNPs_mart_result.csv")
frozen_rsid_fn <- file.path(inputs, "validated_rsid_grch37_lookup.tsv")

dir.create(outputs, recursive = TRUE, showWarnings = FALSE)

required_columns <- c(
    "Validated Variant rsID", "Chr", "Loc (hg38)", "GWAS_SNP", "Target Gene"
)

if (!file.exists(workbook_fn)) {
    stop("Alsheik workbook not found: ", workbook_fn)
}
if (!file.exists(chain_fn)) {
    stop("hg38-to-hg19 chain file not found: ", chain_fn)
}
if (!file.exists(cached_rsid_fn)) {
    stop("Offline GRCh37 RSID cache not found: ", cached_rsid_fn)
}
if (!file.exists(frozen_rsid_fn)) {
    stop("Frozen validated-RSID lookup not found: ", frozen_rsid_fn,
         ". Preserve the previous output lookup in the inputs directory before rerunning.")
}

alsheik <- readxl::read_excel(workbook_fn, .name_repair = "minimal")
missing_columns <- setdiff(required_columns, names(alsheik))
if (length(missing_columns) > 0) {
    stop("Workbook is missing required columns: ", paste(missing_columns, collapse = ", "))
}

normalise_chr <- function(x) {
    x <- trimws(as.character(x))
    x <- sub("^chr", "", x, ignore.case = TRUE)
    x[x == "" | is.na(x)] <- NA_character_
    x
}

normalise_rsid <- function(x) {
    x <- trimws(as.character(x))
    valid <- !is.na(x) & grepl("^rs[0-9]+$", x, ignore.case = TRUE)
    x[!valid] <- NA_character_
    tolower(x)
}

alsheik <- alsheik %>%
    dplyr::mutate(
        alsheik_record_id = dplyr::row_number(),
        validated_rsid = normalise_rsid(`Validated Variant rsID`),
        gwas_proxy_rsid = normalise_rsid(GWAS_SNP),
        source_chr_hg38 = normalise_chr(Chr),
        source_pos_hg38 = suppressWarnings(as.integer(`Loc (hg38)`))
    )

if (any(!is.na(alsheik$source_pos_hg38) & alsheik$source_pos_hg38 < 1L)) {
    stop("Workbook contains non-positive hg38 positions.")
}

chain <- rtracklayer::import.chain(chain_fn)
source_positions <- alsheik %>%
    dplyr::filter(!is.na(source_chr_hg38), !is.na(source_pos_hg38)) %>%
    dplyr::distinct(source_chr_hg38, source_pos_hg38) %>%
    dplyr::mutate(position_key = dplyr::row_number())

lifted_positions <- source_positions
if (nrow(source_positions) > 0) {
    source_gr <- GenomicRanges::GRanges(
        seqnames = paste0("chr", source_positions$source_chr_hg38),
        ranges = IRanges::IRanges(
            start = source_positions$source_pos_hg38,
            end = source_positions$source_pos_hg38
        )
    )
    lifted <- rtracklayer::liftOver(source_gr, chain)
    lifted_positions$lift_over_count <- lengths(lifted)
    lifted_positions$lift_chr_hg19 <- NA_character_
    lifted_positions$lift_pos_hg19 <- NA_integer_
    unique_lifts <- which(lengths(lifted) == 1L)
    if (length(unique_lifts) > 0) {
        unique_ranges <- unlist(lifted[unique_lifts], use.names = FALSE)
        lifted_positions$lift_chr_hg19[unique_lifts] <-
            as.character(GenomicRanges::seqnames(unique_ranges))
        lifted_positions$lift_pos_hg19[unique_lifts] <-
            GenomicRanges::start(unique_ranges)
    }
} else {
    lifted_positions$lift_over_count <- integer()
    lifted_positions$lift_chr_hg19 <- character()
    lifted_positions$lift_pos_hg19 <- integer()
}

cached_rsid <- readr::read_csv(cached_rsid_fn, show_col_types = FALSE) %>%
    dplyr::transmute(
        refsnp_id = normalise_rsid(refsnp_id),
        chr_name = normalise_chr(chr_name),
        chrom_start = suppressWarnings(as.integer(chrom_start)),
        lookup_source = "existing_grch37_cache"
    ) %>%
    dplyr::filter(
        !is.na(refsnp_id), !is.na(chr_name), !is.na(chrom_start), chrom_start > 0L
    ) %>%
    dplyr::distinct()

frozen_rsid <- readr::read_tsv(frozen_rsid_fn, show_col_types = FALSE) %>%
    dplyr::select(refsnp_id = validated_rsid, rsid_candidate_positions) %>%
    tidyr::separate_rows(rsid_candidate_positions, sep = ";") %>%
    dplyr::mutate(
        lookup_source = "frozen_rsid_lookup",
        refsnp_id = normalise_rsid(refsnp_id),
        position_match = stringr::str_match(
            rsid_candidate_positions,
            "^chr([^:]+):([0-9]+)$"
        ),
        chr_name = position_match[, 2],
        chrom_start = suppressWarnings(as.integer(position_match[, 3]))
    ) %>%
    dplyr::filter(!is.na(refsnp_id), !is.na(chr_name), !is.na(chrom_start)) %>%
    dplyr::select(refsnp_id, chr_name, chrom_start, lookup_source) %>%
    dplyr::distinct()
cached_rsid <- dplyr::bind_rows(cached_rsid, frozen_rsid) %>%
    dplyr::distinct(refsnp_id, chr_name, chrom_start, lookup_source)

validated_rsids <- sort(unique(stats::na.omit(alsheik$validated_rsid)))
message(
    "Validated RSIDs absent from the offline GRCh37 lookup: ",
    length(setdiff(validated_rsids, cached_rsid$refsnp_id)),
    "; their hg19 coordinates will be determined by liftOver where possible."
)

rsid_positions <- cached_rsid %>%
    dplyr::distinct(refsnp_id, chr_name, chrom_start, lookup_source) %>%
    dplyr::mutate(
        primary_chromosome = grepl(
            "^(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$",
            chr_name,
            ignore.case = TRUE
        ),
        position_key = dplyr::if_else(
            !is.na(chr_name) & !is.na(chrom_start),
            paste(chr_name, chrom_start, sep = ":"),
            NA_character_
        )
    )

rsid_mapping <- tibble::tibble(validated_rsid = validated_rsids) %>%
    dplyr::left_join(
        rsid_positions,
        by = c("validated_rsid" = "refsnp_id")
    ) %>%
    dplyr::group_by(validated_rsid) %>%
    dplyr::summarise(
        rsid_mapping_count = length(unique(stats::na.omit(position_key[primary_chromosome]))),
        rsid_candidate_positions = {
            valid <- !is.na(position_key)
            candidates <- unique(paste0("chr", chr_name[valid], ":", chrom_start[valid]))
            if (length(candidates) == 0) NA_character_ else paste(sort(candidates), collapse = ";")
        },
        rsid_primary_candidate_positions = {
            valid <- primary_chromosome & !is.na(position_key)
            candidates <- unique(paste0("chr", chr_name[valid], ":", chrom_start[valid]))
            if (length(candidates) == 0) NA_character_ else paste(sort(candidates), collapse = ";")
        },
        rsid_alt_contig_positions = {
            valid <- !primary_chromosome & !is.na(position_key)
            candidates <- unique(paste0("chr", chr_name[valid], ":", chrom_start[valid]))
            if (length(candidates) == 0) NA_character_ else paste(sort(candidates), collapse = ";")
        },
        rsid_lookup_source = {
            sources <- unique(stats::na.omit(lookup_source))
            if (length(sources) == 0) NA_character_ else paste(sort(sources), collapse = ";")
        },
        rsid_chr_hg19 = {
            valid <- primary_chromosome & !is.na(position_key)
            if (length(unique(position_key[valid])) == 1L) {
                paste0("chr", chr_name[valid][1])
            } else {
                NA_character_
            }
        },
        rsid_pos_hg19 = {
            valid <- primary_chromosome & !is.na(position_key)
            if (length(unique(position_key[valid])) == 1L) {
                chrom_start[valid][1]
            } else {
                NA_integer_
            }
        },
        .groups = "drop"
    ) %>%
    dplyr::mutate(
        rsid_mapping_status = dplyr::case_when(
            rsid_mapping_count == 0L ~ "no_mapping",
            rsid_mapping_count == 1L ~ "unique_mapping",
            TRUE ~ "multiple_positions"
        )
    )

coordinate_map <- alsheik %>%
    dplyr::left_join(
        lifted_positions %>%
            dplyr::select(
                source_chr_hg38, source_pos_hg38,
                lift_over_count, lift_chr_hg19, lift_pos_hg19
            ),
        by = c("source_chr_hg38", "source_pos_hg38")
    ) %>%
    dplyr::left_join(rsid_mapping, by = "validated_rsid") %>%
    dplyr::mutate(
        lift_over_count = dplyr::coalesce(lift_over_count, 0L),
        rsid_mapping_count = dplyr::coalesce(rsid_mapping_count, 0L),
        rsid_mapping_status = dplyr::coalesce(
            rsid_mapping_status,
            dplyr::if_else(is.na(validated_rsid), "missing_or_invalid_rsid", "no_mapping")
        ),
        lift_chr_is_primary = grepl(
            "^chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$",
            lift_chr_hg19,
            ignore.case = TRUE
        ),
        rsid_liftover_match = purrr::pmap_lgl(
            list(lift_chr_hg19, lift_pos_hg19, rsid_primary_candidate_positions),
            function(chr, pos, candidates) {
                if (is.na(chr) || is.na(pos) || is.na(candidates)) {
                    return(FALSE)
                }
                paste0(chr, ":", pos) %in% strsplit(candidates, ";", fixed = TRUE)[[1]]
            }
        ),
        coordinate_check = dplyr::case_when(
            is.na(source_chr_hg38) | is.na(source_pos_hg38) ~ "invalid_source_hg38_position",
            lift_over_count > 1L ~ "multiple_liftover_positions",
            lift_over_count == 0L & rsid_mapping_count == 0L ~ "no_hg19_mapping",
            lift_over_count == 0L & rsid_mapping_count == 1L ~ "rsid_only",
            lift_over_count == 0L & rsid_mapping_count > 1L ~ "multiple_primary_rsid_positions",
            lift_over_count == 1L & !lift_chr_is_primary ~ "nonprimary_liftover_position",
            lift_over_count == 1L & rsid_mapping_count == 0L ~ "liftover_only",
            lift_over_count == 1L & rsid_liftover_match & rsid_mapping_count == 1L ~ "concordant",
            lift_over_count == 1L & rsid_liftover_match & rsid_mapping_count > 1L ~ "concordant_primary_selected",
            TRUE ~ "rsid_liftover_disagreement"
        ),
        coordinate_source = dplyr::case_when(
            coordinate_check %in% c("concordant", "concordant_primary_selected", "liftover_only") ~ "hg38_coordinate_liftover",
            coordinate_check == "rsid_only" ~ "validated_rsid_grch37_lookup",
            TRUE ~ NA_character_
        ),
        chr_hg19 = dplyr::case_when(
            coordinate_check %in% c("concordant", "concordant_primary_selected", "liftover_only") ~ lift_chr_hg19,
            coordinate_check == "rsid_only" ~ rsid_chr_hg19,
            TRUE ~ NA_character_
        ),
        pos_hg19 = dplyr::case_when(
            coordinate_check %in% c("concordant", "concordant_primary_selected", "liftover_only") ~ lift_pos_hg19,
            coordinate_check == "rsid_only" ~ rsid_pos_hg19,
            TRUE ~ NA_integer_
        )
    )

output_fn <- file.path(outputs, "alsheik_validated_variant_coordinates.tsv")
qc_fn <- file.path(outputs, "alsheik_coordinate_qc.tsv")
lookup_fn <- file.path(outputs, "validated_rsid_grch37_lookup.tsv")

readr::write_tsv(coordinate_map, output_fn, na = "")
coordinate_qc <- coordinate_map %>%
    dplyr::group_by(coordinate_check) %>%
    dplyr::summarise(
        records = dplyr::n(),
        distinct_validated_rsids = dplyr::n_distinct(validated_rsid, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    dplyr::arrange(coordinate_check)
readr::write_tsv(coordinate_qc, qc_fn, na = "")
readr::write_tsv(rsid_mapping, lookup_fn, na = "")

message("Alsheik records: ", nrow(coordinate_map))
message("Validated RSIDs: ", length(validated_rsids))
message("Coordinates written: ", output_fn)
message("QC summary written: ", qc_fn)
message("Rows requiring review: ",
        sum(!coordinate_map$coordinate_check %in%
                c("concordant", "concordant_primary_selected", "liftover_only", "rsid_only")))
message("R version: ", getRversion())
message("R packages: tidyverse, readxl, GenomicRanges, rtracklayer")
