# Fig. 6D: cS2G scores by category (BDNF example in white), Wilcoxon tests and supplementary table.
# Needs cS2G_exploration.R.
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/cS2G_plots.R

library(tidyverse)
library(readxl)
library(stringr)
library(dplyr)
library(GenomicRanges)
library(grid)
library(ggrepel)
library(RColorBrewer)
library(cowplot)


source("src/core/utils.R")

`%||%` <- function(left, right) {
    if (!is.null(left)) left else right
}

GeomFlatViolin <- ggproto(
    "GeomFlatViolin",
    Geom,
    setup_params = function(data, params) {
        params$flipped_aes <- params$flipped_aes %||%
            ggplot2:::has_flipped_aes(data, params)
        params
    },
    setup_data = function(data, params) {
        data <- ggplot2:::flip_data(data, params$flipped_aes)
        data$width <- data$width %||% params$width %||%
            (resolution(data$x, FALSE) * 0.9)

        data <- transform(
            data,
            ymin = y,
            ymax = y,
            xmin = x,
            xmax = x + width / 2
        )

        ggplot2:::flip_data(data, params$flipped_aes)
    },
    draw_group = function(data, panel_scales, coord, flipped_aes = FALSE) {
        data <- ggplot2:::flip_data(data, flipped_aes)

        data <- transform(
            data,
            xminv = x,
            xmaxv = x + violinwidth * (xmax - x)
        )

        new_data <- bind_rows(
            arrange(transform(data, x = xminv), y),
            arrange(transform(data, x = xmaxv), desc(y))
        )
        new_data <- bind_rows(new_data, new_data[1, ])
        new_data <- ggplot2:::flip_data(new_data, flipped_aes)

        ggplot2:::ggname(
            "geom_flat_violin",
            GeomPolygon$draw_panel(new_data, panel_scales, coord)
        )
    },
    draw_key = draw_key_polygon,
    default_aes = aes(
        weight = 1,
        colour = "grey20",
        fill = "white",
        linewidth = 0.3,
        alpha = NA,
        linetype = "solid"
    ),
    required_aes = c("x", "y"),
    extra_params = c("na.rm", "orientation")
)

geom_flat_violin <- function(mapping = NULL,
                             data = NULL,
                             stat = "ydensity",
                             position = "identity",
                             ...,
                             trim = TRUE,
                             scale = "area",
                             na.rm = FALSE,
                             orientation = NA,
                             show.legend = NA,
                             inherit.aes = TRUE) {
    layer(
        data = data,
        mapping = mapping,
        stat = stat,
        geom = GeomFlatViolin,
        position = position,
        show.legend = show.legend,
        inherit.aes = inherit.aes,
        params = list(
            trim = trim,
            scale = scale,
            na.rm = na.rm,
            orientation = orientation,
            ...
        )
    )
}

# Define input and output directories
inputs <- "data/analysis/figure6/inputs"
outputs <- "data/analysis/figure6/outputs"
dir.create(file.path(outputs, "plots"), recursive = TRUE, showWarnings = FALSE)

# Load TargPred dataset and validated GWAS variants
loci_in_GRBs.df <- read.csv("data/processed/loci_in_GRBs.df.csv")

#LOG file
log_fn <- file.path("data/processed/logs", "analysis_log.txt")

# Define genehancer associations files and hg19 gene 
# Define grb with targets
grbs_with_targets_fn <- file.path("data/processed/GRBs_with_targets.gr.rds")

# GRB enhancers with target genes and empP values
f5_enhancers_fn <- file.path(outputs, "empP_of_GRB_genes.gr.rds")

# enhancer_tra

# cS2G annotation with categories
cs2g_gr_fn <- file.path(outputs, "cs2g_gr.rds")

# BDNF example files
bdnf_enh_fn <- file.path(inputs, "empP_bdnf_lrr.gr.rds")
bdnf_loci_fn <- file.path(inputs, "loci_bdnf_lrr.gr.rds")


# Load data
grb <- readRDS(grbs_with_targets_fn)
# grb_enhancers <- readRDS(f5_enhancers_fn)
cs2g_gr <- readRDS(cs2g_gr_fn)
bdnf_enh <- readRDS(bdnf_enh_fn)
bdnf_loci <- readRDS(bdnf_loci_fn)




# Convert cs2g_gr to data frame and use 'score' column for plotting
cs2g_df <- as.data.frame(cs2g_gr)


### Add BDNF highlighting to cs2g_gr ###

# Add one overlap column per unique BDNF enhancer plus an aggregate flag.
bdnf_unique_enh <- unique(granges(bdnf_enh))
bdnf_example_cols <- paste0("BDNF_example_", seq_along(bdnf_unique_enh))

for (i in seq_along(bdnf_unique_enh)) {
    mcols(cs2g_gr)[[bdnf_example_cols[i]]] <- overlapsAny(cs2g_gr, bdnf_unique_enh[i])
}

cs2g_gr$BDNF_example_any <- apply(
    as.data.frame(mcols(cs2g_gr)[, bdnf_example_cols, drop = FALSE]),
    1,
    any
)

# Build a readable label: "Enh N [+ Enh M ...] - gene" for rows that hit at least one BDNF enhancer.
local({
    flags_df <- as.data.frame(mcols(cs2g_gr)[, bdnf_example_cols, drop = FALSE])
    enh_str  <- apply(flags_df, 1, function(row) {
        idx <- which(row)
        if (length(idx) == 0L) return(NA_character_)
        paste(paste0("Enh ", idx), collapse = " + ")
    })
    mcols(cs2g_gr)$BDNF_example_label <<- ifelse(
        is.na(enh_str),
        NA_character_,
        paste0(enh_str, " - ", cs2g_gr$gene)
    )
})


### Raindrop plots ####

category_palette <- c("0" =  "#D9A60D", "1" = "#4E7DD9", "2" =  "#143159")
color_pink <- brewer.pal(8, "PiYG")

cs2g_raincloud_df <- as.data.frame(cs2g_gr) %>%
    filter(!is.na(category), !is.na(cS2G)) %>%
    mutate(
        category = factor(as.character(category), levels = c("0", "1", "2")),
        category_num = c("0" = 1, "1" = 2, "2" = 3)[as.character(category)] |> as.numeric(),
        bdnf_color = dplyr::case_when(
            BDNF_example_any                     ~ color_pink[2],
            TRUE                                 ~ NA_character_
        )
    ) 
    # filter(cS2G > 0.1) # filter out scores above 0.




p_raincloud_flipped <- ggplot(cs2g_raincloud_df,
    aes(y = category_num, x = cS2G, fill = category)
) +
    geom_flat_violin(
        orientation = "y",
        position = position_nudge(y = 0.18),
        adjust = 1.2,
        trim = FALSE,
        alpha = 0.9,
        colour = NA
    ) +
    geom_point(
        aes(y = category_num - 0.16, colour = category),
        position = position_jitter(height = 0.05, width = 0),
        size = 0.4,
        shape = 16,
        alpha = 0.45,
        show.legend = FALSE
    ) +
    geom_point(
        data = ~ dplyr::filter(.x, BDNF_example_any),
        aes(y = category_num - 0.16),
        position = position_jitter(height = 0.05, width = 0),
        size = 2,
        shape = 21,
        stroke = 0.45,
        fill = "white",
        colour = "black",
        alpha = 1,
        show.legend = FALSE
    ) +
    geom_text_repel(
        data = ~ dplyr::filter(.x, BDNF_example_any),
        aes(y = category_num - 0.16, label = BDNF_example_label),
        size = 2,
        colour = "black",
        nudge_y = 0.15,
        direction = "y",
        segment.size = 0.3,
        segment.colour = "black",
        show.legend = FALSE,
        seed = 42
    ) +
    geom_boxplot(
        width = 0.12,
        outlier.shape = NA,
        alpha = 0.7,
        colour = "black",
        orientation = "y"
    ) +
    scale_y_continuous(
        breaks = c(1, 2, 3),
        labels = c("0", "1", "2"),
        sec.axis = dup_axis(labels = NULL) # remove right-side y axis labels/ticks
    ) +
    scale_fill_manual(values = category_palette, name = "Category") +
    scale_colour_manual(values = category_palette, guide = "none") +
    labs(
        x = "cS2G Score",
        y = NULL,
        title = NULL
    ) +
    # xlim(0, 0.5) + # zoom in on the score range of interest
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

png(file.path(outputs, "plots", "cS2G_score_raincloud_by_category.png"), width = 21/3, height = 8, units = "cm", res = 600)
print(p_raincloud_flipped)
dev.off()

svg(file.path(outputs, "plots", "cS2G_score_raincloud_by_category.svg"), width = (21/3) / 2.54, height = 8 / 2.54)
print(p_raincloud_flipped)
dev.off()


# Colored variant with per-enhancer highlight colors
p_raincloud_flipped_colored <- ggplot(cs2g_raincloud_df,
    aes(y = category_num, x = cS2G, fill = category)
) +
    geom_flat_violin(
        orientation = "y",
        position = position_nudge(y = 0.18),
        adjust = 1.2,
        trim = FALSE,
        alpha = 0.9,
        colour = NA
    ) +
    geom_point(
        aes(y = category_num - 0.16, colour = category),
        position = position_jitter(height = 0.05, width = 0),
        size = 0.4,
        shape = 16,
        alpha = 0.45,
        show.legend = FALSE
    ) +
    geom_point(
        data = ~ dplyr::filter(.x, BDNF_example_any),
        aes(y = category_num - 0.16, fill = I(bdnf_color)),
        position = position_jitter(height = 0.05, width = 0),
        size = 0.6,
        shape = 21,
        stroke = 0.45,
        colour = "black",
        alpha = 1,
        show.legend = FALSE
    ) +
    geom_text_repel(
        data = ~ dplyr::filter(.x, BDNF_example_any),
        aes(y = category_num - 0.16, label = gene),
        size = 2,
        colour = "black",
        nudge_y = 0.15,
        direction = "y",
        segment.size = 0.3,
        segment.colour = "black",
        show.legend = FALSE,
        alpha = 1,
        seed = 42
    ) +
    geom_boxplot(
        width = 0.12,
        outlier.shape = NA,
        alpha = 0.7,
        colour = "black",
        orientation = "y"
    ) +
    scale_y_continuous(
        breaks = c(1, 2, 3),
        labels = c("Category 0", "Category 1", "Category 2"),
        sec.axis = dup_axis(labels = NULL)
    ) +
    scale_fill_manual(values = category_palette, name = "Category") +
    scale_colour_manual(values = category_palette, guide = "none") +
    labs(
        x = "cS2G Score",
        y = NULL,
        title = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

# png(file.path(outputs, "plots", "cS2G_score_raincloud_BDNF_colored.png"), width = 21/3, height = 8, units = "cm", res = 600)
# print(p_raincloud_flipped_colored)
# dev.off()

# svg(file.path(outputs, "plots", "cS2G_score_raincloud_BDNF_colored.svg"), width = (21/3) / 2.54, height = 8 / 2.54)
# print(p_raincloud_flipped_colored)
# dev.off()


# Standalone legend-only plot for highlighted BDNF enhancer groups.
highlight_legend_df <- data.frame(
    enhancer_group = factor(c("Enh1 + Enh2 + Enh3 + Enh4"), levels = c("Enh1 + Enh2 + Enh3 + Enh4")),
    x = 1:3,
    y = 1
)

highlight_legend_palette <- c(
    "Enh1 + Enh2 + Enh3 + Enh4" = color_pink[2]
)

# Build a temporary plot, extract only its legend, and draw that legend to SVG.
p_cs2g_highlight_legend_tmp <- ggplot(
    highlight_legend_df,
    aes(x = x, y = y, fill = enhancer_group)
) +
    geom_point(shape = 21, size = 3.2, colour = "black") +
    scale_fill_manual(values = highlight_legend_palette, name = "Highlighted Enhancers", drop = FALSE) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.2, colour = "black"))) +
    theme_void() +
    theme(legend.position = "right")

cs2g_highlight_legend_grob <- cowplot::get_legend(p_cs2g_highlight_legend_tmp)

# svg(file.path(outputs, "plots", "cS2G_score_raincloud_BDNF_highlight_legend.svg"), width = 6 / 2.54, height = 4 / 2.54)
# grid.newpage()
# grid.draw(cs2g_highlight_legend_grob)
# dev.off()


# Calculate wilcoxon test for score differences between categories
wilcox_0_1 <- wilcox.test(cS2G ~ category, data = filter(cs2g_raincloud_df, category %in% c("0", "1")))
wilcox_0_2 <- wilcox.test(cS2G ~ category, data = filter(cs2g_raincloud_df, category %in% c("0", "2")))
wilcox_1_2 <- wilcox.test(cS2G ~ category, data = filter(cs2g_raincloud_df, category %in% c("1", "2")))

# Store p-values, medians, and group sizes
wilcox_results <- data.frame(
    comparison = c("0 vs 1", "0 vs 2", "1 vs 2"),
    p_value = c(wilcox_0_1$p.value, wilcox_0_2$p.value, wilcox_1_2$p.value),
    category = c("0", "1", "2"),
    median = c(
        median(filter(cs2g_raincloud_df, category == "0")$cS2G, na.rm = TRUE),
        median(filter(cs2g_raincloud_df, category == "1")$cS2G, na.rm = TRUE),
        median(filter(cs2g_raincloud_df, category == "2")$cS2G, na.rm = TRUE)
    ),
    number_of_category = c(
        nrow(filter(cs2g_raincloud_df, category == "0")),
        nrow(filter(cs2g_raincloud_df, category == "1")),
        nrow(filter(cs2g_raincloud_df, category == "2"))
    )
)

print(wilcox_results)

# Save results as csv
write.csv(wilcox_results, file.path(outputs, "cS2G_score_category_wilcox_results.csv"), row.names = FALSE)

# Directional Wilcoxon summary with effect size
get_wilcox_direction <- function(data, group_a, group_b) {
    x <- data %>%
        filter(category == group_a) %>%
        pull(cS2G)
    y <- data %>%
        filter(category == group_b) %>%
        pull(cS2G)

    test_out <- wilcox.test(x, y, conf.int = TRUE, exact = FALSE)

    n_x <- length(x)
    n_y <- length(y)
    u_stat <- as.numeric(test_out$statistic) - n_x * (n_x + 1) / 2
    rank_biserial <- 2 * u_stat / (n_x * n_y) - 1

    tibble(
        comparison = paste0(group_a, " vs ", group_b),
        p_value = test_out$p.value,
        hl_shift = unname(test_out$estimate),
        conf_low = test_out$conf.int[1],
        conf_high = test_out$conf.int[2],
        rank_biserial = rank_biserial,
        direction = case_when(
            rank_biserial > 0 ~ paste0(group_a, " > ", group_b),
            rank_biserial < 0 ~ paste0(group_a, " < ", group_b),
            TRUE ~ "no difference"
        )
    )
}

wilcox_direction_results <- bind_rows(
    get_wilcox_direction(cs2g_raincloud_df, "0", "1"),
    get_wilcox_direction(cs2g_raincloud_df, "0", "2"),
    get_wilcox_direction(cs2g_raincloud_df, "1", "2")
)

print(wilcox_direction_results)

write.csv(
    wilcox_direction_results,
    file.path(outputs, "cS2G_score_category_wilcox_direction_results.csv"),
    row.names = FALSE
)



# Prepare supplemental table with selected columns
cs2g_supplemental <- as.data.frame(cs2g_gr) %>%
    dplyr::select(
        seqnames,
        start,
        end,
        SNP,
        POS,
        gene,
        ensembl_gene_id,
        DISEASE.TRAIT,
        cS2G,
        category
    ) %>%
    dplyr::mutate(
        locus_position = paste0(seqnames, ":", start, "-", end),
        .before = seqnames
    ) %>%
    dplyr::select(-seqnames, -start, -end) %>%
    dplyr::rename(
        "Locus Position" = locus_position,
        "SNP" = SNP,
        "SNP Position" = POS,
        "Target Gene" = gene,
        "Ensembl ID" = ensembl_gene_id,
        "Disease Trait" = DISEASE.TRAIT,
        "cS2G Score" = cS2G,
        "GRB Model Category" = category
    )

write.csv(
    cs2g_supplemental,
    file.path(outputs, "cS2G_supplemental_table.csv"),
    row.names = FALSE
)