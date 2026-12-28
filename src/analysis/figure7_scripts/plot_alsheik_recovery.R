# Plot the GRB target-recovery gene-count heatmap for the Alsheik annotations.

library(tidyverse)

outputs <- "data/analysis/figure7/outputs"
plots_dir <- file.path(outputs, "plots")
summary_fn <- file.path(outputs, "alsheik_annotations_by_record.tsv")
coverage_fn <- file.path(outputs, "alsheik_method_coverage.tsv")
annotations_fn <- file.path(outputs, "alsheik_method_gene_annotations_full.tsv")

required_files <- c(summary_fn, coverage_fn, annotations_fn)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
    stop("Required annotation output(s) missing: ", paste(missing_files, collapse = ", "))
}
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
plot_log_fn <- file.path(outputs, "alsheik_recovery_plot_log.txt")
writeLines("Alsheik recovery plotting summary", plot_log_fn)

log_plot_message <- function(...) {
    text <- paste0(...)
    message(text)
    cat(text, "\n", file = plot_log_fn, append = TRUE, sep = "")
}

summary <- readr::read_tsv(summary_fn, show_col_types = FALSE) %>%
    mutate(alsheik_record_id = as.integer(alsheik_record_id))
coverage <- readr::read_tsv(coverage_fn, show_col_types = FALSE) %>%
    mutate(
        alsheik_record_id = as.integer(alsheik_record_id),
        method_status = as.character(method_status)
    )
annotations <- readr::read_tsv(annotations_fn, show_col_types = FALSE) %>%
    mutate(
        alsheik_record_id = as.integer(alsheik_record_id),
        method = as.character(method)
    )

recovery_columns <- c(
    targPred = "targPred_target_recovered",
    ABC = "ABC_target_recovered",
    GeneHancer = "GeneHancer_target_recovered",
    cS2G = "cS2G_target_recovered"
)
required_summary_columns <- c(
    "alsheik_record_id", "Target Gene", "target_gene_mapping_status",
    "validated_rsid", "chr_hg19", "pos_hg19",
    unname(recovery_columns)
)
missing_summary_columns <- setdiff(required_summary_columns, names(summary))
if (length(missing_summary_columns)) {
    stop("Summary table is missing columns: ", paste(missing_summary_columns, collapse = ", "))
}
required_coverage_columns <- c("alsheik_record_id", "method", "method_status")
missing_coverage_columns <- setdiff(required_coverage_columns, names(coverage))
if (length(missing_coverage_columns)) {
    stop("Coverage table is missing columns: ", paste(missing_coverage_columns, collapse = ", "))
}
required_annotation_columns <- c(
    "alsheik_record_id", "method", "chr_hg19", "pos_hg19", "predicted_gene", "score"
)
missing_annotation_columns <- setdiff(required_annotation_columns, names(annotations))
if (length(missing_annotation_columns)) {
    stop("Detailed annotation table is missing columns: ",
         paste(missing_annotation_columns, collapse = ", "))
}

if (anyDuplicated(summary$alsheik_record_id)) {
    stop("Summary table must contain exactly one row per Alsheik record.")
}
gh_scores <- annotations$score[annotations$method == "GeneHancer"]
if (any(is.na(gh_scores) | gh_scores <= 250)) {
    stop("GeneHancer annotations include missing or unfiltered scores; rerun the full workflow.")
}

available_statuses <- coverage %>%
    mutate(
        method_available = case_when(
            method == "targPred" ~ method_status %in%
                c("gene_link_recovered", "no_gene_link_in_overlapped_GRB"),
            method %in% c("ABC", "GeneHancer") ~ method_status %in%
                c("gene_link_recovered", "no_gene_link_at_variant"),
            method == "cS2G" ~ method_status %in%
                c("gene_link_recovered", "variant_in_index_no_gene_link"),
            TRUE ~ FALSE
        )
    ) %>%
    select(alsheik_record_id, method, method_available) %>%
    distinct() %>%
    pivot_wider(
        names_from = method,
        values_from = method_available,
        names_prefix = "available_",
        values_fill = FALSE
    )
if ("n_overlapping_grbs" %in% names(coverage)) {
    grb_status <- coverage %>%
        group_by(alsheik_record_id) %>%
        summarise(
            grb_overlap = any(n_overlapping_grbs > 0L, na.rm = TRUE),
            .groups = "drop"
        )
} else {
    grb_status <- coverage %>%
        filter(method == "targPred") %>%
        transmute(
            alsheik_record_id,
            grb_overlap = method_status %in%
                c("gene_link_recovered", "no_gene_link_in_overlapped_GRB")
        ) %>%
        distinct()
    message(
        "Coverage table has no n_overlapping_grbs column; deriving GRB overlap ",
        "from targPred coverage statuses."
    )
}

target_is_usable <- !is.na(summary[["Target Gene"]]) &
    str_trim(as.character(summary[["Target Gene"]])) != "" &
    !str_to_upper(str_trim(as.character(summary[["Target Gene"]]))) %in%
        c("NA", "N/A", "UNCLEAR", "UNKNOWN", "NONE", "NULL", "-") &
    !is.na(summary$target_gene_mapping_status) &
    summary$target_gene_mapping_status != "unresolved_target_gene"

plot_records <- summary %>%
    mutate(
        target_is_usable = target_is_usable,
        across(
            all_of(unname(recovery_columns)),
            ~ !is.na(.x) & .x == "Yes"
        )
    ) %>%
    left_join(available_statuses, by = "alsheik_record_id") %>%
    left_join(grb_status, by = "alsheik_record_id")

recovery_fields <- c(
    targPred = "targPred_target_recovered",
    ABC = "ABC_target_recovered",
    GeneHancer = "GeneHancer_target_recovered",
    cS2G = "cS2G_target_recovered"
)
heatmap_methods <- c("targPred", "ABC", "GeneHancer", "cS2G")
availability_fields <- paste0("available_", heatmap_methods)
missing_availability <- setdiff(availability_fields, names(plot_records))
if (length(missing_availability)) {
    stop("Coverage table lacks availability for: ",
         paste(sub("^available_", "", missing_availability), collapse = ", "))
}

jointly_evaluable <- plot_records %>%
    filter(grb_overlap %in% TRUE, target_is_usable,
           if_all(all_of(availability_fields), ~ .x %in% TRUE))
joint_recoveries <- vapply(heatmap_methods, function(method) {
    sum(jointly_evaluable[[recovery_fields[[method]]]] %in% TRUE)
}, integer(1))
log_plot_message(
    "GRB-overlapping: ", nrow(jointly_evaluable),
    " jointly evaluable records; recoveries per method: ",
    paste(names(joint_recoveries), joint_recoveries, sep = "=", collapse = ", ")
)
grb_snp_records <- plot_records %>%
    filter(
        grb_overlap,
        !is.na(chr_hg19),
        !is.na(pos_hg19)
    ) %>%
    mutate(
        variant_key = paste(chr_hg19, pos_hg19, sep = ":"),
        validated_rsid = tolower(as.character(validated_rsid))
    )

if (nrow(grb_snp_records) == 0L) {
    stop("No GRB-overlapping SNPs with resolved hg19 coordinates are available for heatmaps.")
}

snp_target_records <- grb_snp_records %>%
    filter(target_is_usable) %>%
    mutate(
        target_gene_key = str_to_upper(str_trim(as.character(`Target Gene`)))
    ) %>%
    group_by(variant_key, validated_rsid, target_gene_key) %>%
    summarise(
        snp_label = paste0(first(validated_rsid), " — ", first(`Target Gene`)),
        source_record_order = min(alsheik_record_id),
        .groups = "drop"
    )

snp_recovery <- map_dfr(heatmap_methods, function(method_name) {
    availability_field <- paste0("available_", method_name)
    recovery_field <- recovery_fields[[method_name]]
    grb_snp_records %>%
        filter(target_is_usable) %>%
        mutate(target_gene_key = str_to_upper(str_trim(as.character(`Target Gene`)))) %>%
        group_by(variant_key, validated_rsid, target_gene_key) %>%
        summarise(
            method_available = any(
                .data[[availability_field]] %in% TRUE,
                na.rm = TRUE
            ),
            target_recovered = any(
                .data[[availability_field]] %in% TRUE &
                    .data[[recovery_field]] %in% TRUE,
                na.rm = TRUE
            ),
            .groups = "drop"
        ) %>%
        mutate(method = method_name)
})

gene_counts <- annotations %>%
    filter(method %in% heatmap_methods) %>%
    filter(!is.na(predicted_gene), str_trim(predicted_gene) != "") %>%
    mutate(
        variant_key = paste(
            if_else(str_starts(chr_hg19, "chr"), chr_hg19, paste0("chr", chr_hg19)),
            pos_hg19,
            sep = ":"
        )
    ) %>%
    distinct(variant_key, method, predicted_gene) %>%
    count(variant_key, method, name = "n_assigned_genes")

snp_heatmap_data <- snp_recovery %>%
    left_join(gene_counts, by = c("variant_key", "method")) %>%
    mutate(
        n_assigned_genes = replace_na(n_assigned_genes, 0L),
        target_recovered_gene_count = case_when(
            !method_available ~ NA_integer_,
            target_recovered ~ n_assigned_genes,
            TRUE ~ 0L
        )
    ) %>%
    left_join(
        snp_target_records,
        by = c("variant_key", "validated_rsid", "target_gene_key")
    )

recovery_patterns <- snp_recovery %>%
    arrange(match(method, heatmap_methods)) %>%
    group_by(variant_key, validated_rsid, target_gene_key) %>%
    summarise(
        recovery_pattern = paste(
            if_else(
                method_available,
                if_else(target_recovered, "1", "0"),
                "?"
            ),
            collapse = ""
        ),
        .groups = "drop"
    )
snp_ordering <- snp_target_records %>%
    left_join(
        recovery_patterns,
        by = c("variant_key", "validated_rsid", "target_gene_key")
    ) %>%
    add_count(recovery_pattern, name = "pattern_frequency") %>%
    arrange(
        desc(pattern_frequency),
        recovery_pattern,
        source_record_order,
        validated_rsid,
        target_gene_key
    )
recovered_target_pairs <- snp_recovery %>%
    group_by(variant_key, validated_rsid, target_gene_key) %>%
    summarise(any_target_recovered = any(target_recovered), .groups = "drop") %>%
    filter(any_target_recovered) %>%
    left_join(
        snp_target_records,
        by = c("variant_key", "validated_rsid", "target_gene_key")
    ) %>%
    pull(snp_label)
snp_heatmap_data <- snp_heatmap_data %>%
    filter(snp_label %in% recovered_target_pairs)
snp_ordering <- snp_ordering %>%
    filter(snp_label %in% unique(snp_heatmap_data$snp_label))
snp_order <- snp_ordering$snp_label
if (!length(snp_order)) {
    stop("No GRB-overlapping SNP-target pairs have a recovered target gene in the heatmap methods.")
}

snp_heatmap_data <- snp_heatmap_data %>%
    mutate(
        snp_label = factor(snp_label, levels = rev(snp_order)),
        method = factor(method, levels = heatmap_methods),
        gene_count_bin = case_when(
            !method_available ~ "Not available",
            target_recovered_gene_count == 0L ~ "0",
            target_recovered_gene_count == 1L ~ "1",
            target_recovered_gene_count <= 3L ~ "2-3",
            target_recovered_gene_count <= 5L ~ "4-5",
            target_recovered_gene_count <= 10L ~ "6-10",
            TRUE ~ ">10"
        ),
        gene_count_bin = factor(
            gene_count_bin,
            levels = c("0", "1", "2-3", "4-5", "6-10", ">10", "Not available")
        )
    )

heatmap_method_labels <- c(
    targPred = "targPred",
    ABC = "ABC",
    GeneHancer = "GeneHancer*",
    cS2G = "cS2G"
)
if (length(snp_order) <= 43L) {
    stop("The split gene-count heatmap requires more than 43 SNP-target pairs; found ",
         length(snp_order), ".")
}
if (length(snp_order) != 79L) {
    warning(
        "Expected 79 SNP-target pairs for the 43/36 split; found ", length(snp_order),
        ". All pairs after the first 43 will appear in the right panel."
    )
}

make_panel_rows <- function(panel_order) {
    patterns <- snp_ordering$recovery_pattern[match(panel_order, snp_ordering$snp_label)]
    gap_after <- c(0, as.integer(tail(patterns, -1) != head(patterns, -1)))
    row_position <- seq_along(panel_order) + 0.3 * cumsum(gap_after)
    tibble(
        snp_label = panel_order,
        y = max(row_position) - row_position + 1
    )
}

make_gene_count_panel <- function(panel_rows, show_legend) {
    ggplot(
        snp_heatmap_data %>%
            filter(snp_label %in% panel_rows$snp_label) %>%
            mutate(y = panel_rows$y[match(as.character(snp_label), panel_rows$snp_label)]),
        aes(x = method, y = y, fill = gene_count_bin)
    ) +
        geom_tile(color = "white", linewidth = 0.25, height = 1) +
        scale_fill_manual(
            values = c(
                "0" = "gray80",
                "1" = "#FCB5B5",
                "2-3" = "#F56A6A",
                "4-5" = "red",
                "6-10" = "#990000",
                ">10" = "#600000",
                "Not available" = "gray80"
            ),
            breaks = c("0", "1", "2-3", "4-5", "6-10", ">10"),
            drop = FALSE,
            name = "Distinct genes assigned"
        ) +
        scale_x_discrete(position = "top", labels = heatmap_method_labels) +
        scale_y_continuous(
            breaks = NULL,
            limits = c(0.5, max(panel_rows$y) + 0.5),
            expand = expansion(mult = 0)
        ) +
        guides(fill = guide_legend(nrow = 1, title.position = "top")) +
        labs(x = NULL, y = NULL) +
        theme_minimal(base_size = 8) +
        theme(
            panel.grid = element_blank(),
            axis.text.x.top = element_text(
                size = 7, angle = 45, hjust = 0, vjust = 0, margin = margin(b = 5)
            ),
            legend.position = if (show_legend) "bottom" else "none",
            legend.justification = "left",
            legend.direction = "horizontal",
            legend.title = element_text(size = 7),
            legend.text = element_text(size = 6),
            legend.key.size = grid::unit(2.5, "mm"),
            legend.spacing.x = grid::unit(0.5, "mm"),
            plot.margin = margin(5, 3, 5, 3)
        )
}

add_panel_row_labels <- function(panel, panel_rows) {
    parts <- strsplit(panel_rows$snp_label, " — ", fixed = TRUE)
    snps <- vapply(parts, `[`, character(1), 1)
    genes <- vapply(parts, `[`, character(1), 2)
    snp_gp <- grid::gpar(fontsize = 6, col = "grey30")
    gene_gp <- grid::gpar(fontsize = 6, fontface = "bold", col = "grey30")
    text_width <- function(labels, gp) {
        do.call(grid::unit.pmax, lapply(labels, function(label) {
            grid::grobWidth(grid::textGrob(label, gp = gp))
        }))
    }
    snp_width <- text_width(snps, snp_gp)
    gene_width <- text_width(genes, gene_gp)
    gap <- grid::unit(2, "mm")
    label_width <- snp_width + gene_width + 2 * gap
    y <- grid::unit((panel_rows$y - 0.5) / max(panel_rows$y), "npc")
    labels <- grid::grobTree(
        grid::textGrob(snps, x = snp_width / 2, y = y, gp = snp_gp),
        grid::textGrob(genes, x = snp_width + gap + gene_width / 2, y = y, gp = gene_gp)
    )
    panel_layout <- panel$layout[panel$layout$name == "panel", ]
    panel <- gtable::gtable_add_cols(panel, label_width, pos = panel_layout$l - 1L)
    gtable::gtable_add_grob(
        panel, labels, t = panel_layout$t, b = panel_layout$b,
        l = panel_layout$l, clip = "off", name = "snp-gene-labels"
    )
}

left_rows <- make_panel_rows(snp_order[seq_len(43L)])
right_rows <- make_panel_rows(snp_order[-seq_len(43L)])
draw_gene_count_heatmap <- function() {
    left_panel <- add_panel_row_labels(
        ggplotGrob(make_gene_count_panel(left_rows, FALSE)), left_rows
    )
    right_panel <- add_panel_row_labels(
        ggplotGrob(make_gene_count_panel(right_rows, TRUE)), right_rows
    )
    common_widths <- grid::unit.pmax(left_panel$widths, right_panel$widths)
    left_panel$widths <- common_widths
    right_panel$widths <- common_widths

    left_panel_row <- left_panel$layout$t[left_panel$layout$name == "panel"]
    right_panel_row <- right_panel$layout$t[right_panel$layout$name == "panel"]
    left_fixed_height <- sum(left_panel$heights[-left_panel_row])
    right_fixed_height <- sum(right_panel$heights[-right_panel_row])
    right_height <- (grid::unit(1, "npc") - left_fixed_height) *
        (max(right_rows$y) / max(left_rows$y)) + right_fixed_height

    grid::grid.newpage()
    grid::pushViewport(grid::viewport(
        x = 0, y = 1, width = 0.5, height = 1, just = c("left", "top")
    ))
    grid::grid.draw(left_panel)
    grid::popViewport()
    grid::pushViewport(grid::viewport(
        x = 0.5, y = 1, width = 0.5, height = right_height, just = c("left", "top")
    ))
    grid::grid.draw(right_panel)
    grid::popViewport()
}

save_gene_count_heatmap <- function(filename, device) {
    if (device == "png") {
        grDevices::png(filename, width = 160 / 25.4, height = 140 / 25.4,
                       units = "in", res = 300)
    } else if (device == "svg") {
        grDevices::svg(filename, width = 160 / 25.4, height = 140 / 25.4)
    } else {
        stop("Unsupported gene-count heatmap device: ", device)
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    draw_gene_count_heatmap()
}

gene_count_heatmap_fn <- file.path(
    plots_dir,
    "alsheik_target_recovery_gene_count_heatmap_grb.png"
)
save_gene_count_heatmap(gene_count_heatmap_fn, "png")
gene_count_heatmap_svg_fn <- file.path(
    plots_dir,
    "alsheik_target_recovery_gene_count_heatmap_grb.svg"
)
save_gene_count_heatmap(gene_count_heatmap_svg_fn, "svg")

log_plot_message(
    "GRB heatmaps include ", length(snp_order),
    " unique SNP-target pairs from ", nrow(grb_snp_records),
    " GRB-overlapping records; only pairs recovered by at least one method are plotted."
)
unavailable_cells <- snp_heatmap_data %>%
    filter(!method_available) %>%
    arrange(match(snp_label, snp_order), method)
log_plot_message(
    "Gene-count heatmap unavailable cells (shown in the same color as 0): ",
    nrow(unavailable_cells)
)
if (nrow(unavailable_cells)) {
    for (i in seq_len(nrow(unavailable_cells))) {
        log_plot_message(
            "  ", as.character(unavailable_cells$snp_label[i]),
            " (", unavailable_cells$variant_key[i], "): ",
            as.character(unavailable_cells$method[i])
        )
    }
}
message("Gene-count heatmap: ", gene_count_heatmap_fn)
message("Gene-count heatmap SVG: ", gene_count_heatmap_svg_fn)
message("Plots saved under: ", plots_dir)
message("Plot log: ", plot_log_fn)
