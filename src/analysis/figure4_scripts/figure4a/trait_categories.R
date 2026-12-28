# Fig. 4A, step 1: trait categories (DISEASE / PROPERTY / INFORMATION / NA).
# Same logic as the production extracting_per_trait_data.R (categorize_efo_ids).
# Differences: rols >= 2.30 API (Term()), lookups cached per unique EFO ID and run in parallel,
# and the category column is written (the original writes trait_info without it).
# Ontologies are queried live from OLS, so a few terms can differ from the production run.
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4a/trait_categories.R
suppressPackageStartupMessages({library(rols); library(dplyr); library(stringr); library(parallel)})
project_dir <- getwd()
OUT <- file.path(project_dir, "data/analysis/figure4/figure4a/outputs")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

categorize_efo_ids <- function(efo_id, efo, mondo, hop = 0) {
  trm <- tryCatch({
    if (str_detect(efo_id, "^EFO:")) Term(efo, efo_id) else Term(mondo, efo_id)
  }, error = function(e) NULL)
  if (is.null(trm)) return("QUERY_ERROR")   # retried on the next run, NA in the output
  if (str_detect(termLabel(trm), "obsolete")) {
    # EFO has obsoleted many disease terms in favour of MONDO after the production run; the
    # GWAS Catalog still uses the old IDs. Follow "term replaced by" (up to 3 hops).
    rep <- unlist(trm@annotation[["term replaced by"]])
    if (length(rep) == 0 || hop >= 3) return("OBSOLETE")
    rep_id <- sub("_", ":", sub("^.*/", "", rep[1]))
    return(categorize_efo_ids(rep_id, efo, mondo, hop + 1))
  }
  anc <- tryCatch(ancestors(trm), error = function(e) "QUERY_ERROR")
  if (identical(anc, "QUERY_ERROR")) return("QUERY_ERROR")
  if (is.null(anc)) return(NA_character_)
  ids <- names(anc@x)
  if ("EFO:0000408" %in% ids) return("DISEASE")
  if ("MONDO:0000001" %in% ids) return("DISEASE")
  if ("BFO:0000020" %in% ids) return("PROPERTY")
  if ("IAO:0000030" %in% ids) return("INFORMATION")
  NA_character_
}

gwas.df <- read.csv(file.path(project_dir, "data/outputs/gwas_associations.csv"),
                    stringsAsFactors = FALSE)
efo_mappings <- read.csv(file.path(project_dir, "data/inputs/GWAS_2026/gwas-efo-trait-mappings.tsv"),
                         sep = "\t", header = TRUE)

trait_info <- gwas.df %>% select(MAPPED_TRAIT) %>% distinct() %>%
  left_join(select(efo_mappings, EFO.term, EFO.URI), by = c("MAPPED_TRAIT" = "EFO.term")) %>%
  distinct() %>%
  mutate(EFO_ID = str_split(EFO.URI, "/", simplify = TRUE)[, 5]) %>%
  select(MAPPED_TRAIT, EFO_ID) %>%
  mutate(EFO_ID = trimws(str_replace(EFO_ID, "_", ":"))) %>%
  filter(!str_detect(EFO_ID, "OBA"))

ids <- unique(trait_info$EFO_ID)
cache_fn <- file.path(OUT, "efo_category_cache.tsv")
cache <- if (file.exists(cache_fn)) read.delim(cache_fn, stringsAsFactors = FALSE) else
  data.frame(EFO_ID = character(), category = character())
cache <- filter(cache, is.na(category) | !category %in% c("QUERY_ERROR", "OBSOLETE"))
todo <- setdiff(ids, cache$EFO_ID)
message(length(ids), " EFO IDs, ", length(todo), " to query")

efo <- Ontology("efo"); mondo <- Ontology("mondo")
chunks <- split(todo, ceiling(seq_along(todo) / 200))
for (k in seq_along(chunks)) {
  cat_k <- unlist(mclapply(chunks[[k]], categorize_efo_ids, efo = efo, mondo = mondo, mc.cores = 8))
  cache <- rbind(cache, data.frame(EFO_ID = chunks[[k]], category = cat_k))
  write.table(cache, cache_fn, sep = "\t", quote = FALSE, row.names = FALSE)
  message("chunk ", k, "/", length(chunks), " ", format(Sys.time()))
}

message("query errors: ", sum(cache$category == "QUERY_ERROR", na.rm = TRUE))
trait_info <- left_join(trait_info, cache, by = "EFO_ID") %>%
  mutate(category = ifelse(category == "QUERY_ERROR", NA, category))
write.csv(trait_info, file.path(OUT, "trait_info_with_categories.csv"), row.names = FALSE)
print(table(trait_info$category, useNA = "ifany"))
