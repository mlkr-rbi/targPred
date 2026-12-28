# Fig. 6B: ABC scores by category, Wilcoxon tests and supplementary table. Needs ABC_exploration.R.
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/ABC_plots.R

library(tidyverse)
library(readxl)
library(stringr)
library(dplyr)
library(GenomicRanges)
library(grid)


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
grb_enhancers_fn <- file.path(outputs, "empP_of_GRB_genes.gr.rds")

# ABC enhancers with categories
abc_enhancer_fn <- file.path(outputs, "abc_grb_with_EP_match_all_enhancer-promoters.rds")

# ABC with loci enhancers 
abc_loci_enhancer_fn <- file.path(outputs, "abc_grb_with_loci_associated_EP.rds")

# Enhancers from the BDNF example
bdnf_enh_fn <- file.path(inputs, "empP_bdnf_lrr.gr.rds")


# Load data
grb <- readRDS(grbs_with_targets_fn)
grb_enhancers <- readRDS(grb_enhancers_fn)
abc_enhancers_gr <- readRDS(abc_enhancer_fn)
abc_loci_enh_gr <- readRDS(abc_loci_enhancer_fn)
bdnf_enh <- readRDS(bdnf_enh_fn)



# Subset abc_enhancers_gr to only those that overlap with grb_enhancers because we will be comparing the scores of the enhancers that overlap between the two datasets, and we want to make sure we are comparing the same set of enhancers
abc_grb_overlap <- subsetByOverlaps(abc_enhancers_gr, grb_enhancers)



### Other plots to explore the distribution of scores for GH enhancers in GRBs, split by category and GRB target status, are in GH_exploration.R

# Convert abc_enhancers_gr to data frame and use 'score' column for plotting
abc_enhancers_df <- as.data.frame(abc_grb_overlap)


### Bar plot ###
# Bar plot: ABC enhancers overlapping vs not overlapping GRB enhancers

abc_unique_enh  <- unique(granges(abc_enhancers_gr))
grb_unique_enh <- unique(granges(grb_enhancers))

# Use overlap-based matching because boundaries may differ between datasets
ov_venn <- findOverlaps(abc_unique_enh, grb_unique_enh)
abc_overlapping  <- unique(queryHits(ov_venn))
grb_overlapping <- unique(subjectHits(ov_venn))

# Calculate overlap counts for both ABC and GRB enhancers
abc_overlap   <- length(abc_overlapping)
n_abc_only    <- length(abc_unique_enh) - abc_overlap
grb_overlap  <- length(grb_overlapping)
n_grb_only   <- length(grb_unique_enh) - grb_overlap

# Prepare data for stacked bar plot: two bars (ABC, FANTOM5), each with two stacks (Only, Overlap)
bar_data <- data.frame(
    Set = rep(c("ABC", "FANTOM5"), each = 2),
    Status = rep(c("Do not overlap", "Overlap"), 2),
    Count = c(n_abc_only, abc_overlap, n_grb_only, grb_overlap)
)

# Set colors for stacks
bar_colors <- c("Do not overlap" = "#D9A60D", "Overlap" = "#4E7DD9")
# Plot: two bars (ABC, FANTOM5), each with two stacks, reverse x axis order
p_stacked_bar <- ggplot(bar_data, aes(x = factor(Set, levels = rev(unique(Set))), y = Count, fill = Status)) +
    geom_bar(stat = "identity", width = 0.3, color = "black") +
    labs(
        x = NULL,
        y = "Count of Enhancers",
        fill = NULL,
        title = "ABC vs FANTOM5"
    ) +
    scale_fill_manual(values = bar_colors) +
    theme_minimal(base_size = 10) +
    theme(
        legend.position = c(0, 1), # left upper corner (normalized coordinates)
        legend.justification = c(0, 1),
        panel.grid = element_blank(),
        panel.border = element_blank(), # remove border
        axis.line = element_line(colour = "black", linewidth = 0.5)
    )
png(file.path(outputs, "plots", "ABC_GRB_overlap_stacked_bar.png"), width = 400, height = 400)
print(p_stacked_bar)
dev.off()

# Filter out genes witout ensembl ids
# abc_enhancers_df <- abc_enhancers_df %>%
#     filter(!is.na(ensembl_gene_id))

# Generate a histogram of the score distributiion
p_hist <- ggplot(abc_enhancers_df, aes(x = ABC.Score)) +
    geom_histogram(binwidth = 0.05, fill = "lightblue", color = "black") +
    labs(x = "ABC Score", y = "Count", title = "Distribution of ABC Scores for Enhancers in GRBs") +
    theme_minimal()
png(file.path(outputs, "plots", "ABC_score_distribution_allEnh.png"), width = 800, height = 600)
print(p_hist)
dev.off()



### Raindrop plots ####

category_palette <- c("0" =  "#D9A60D", "1" = "#4E7DD9", "2" =  "#143159")

abc_raincloud_df <- abc_enhancers_df %>%
    filter(!is.na(category), !is.na(ABC.Score)) %>%
    mutate(
        category = factor(as.character(category), levels = c("0", "1", "2")),
        category_num = c("0" = 1, "1" = 2, "2" = 3)[as.character(category)] |> as.numeric()
    ) 
    # filter(ABC.Score > 0.1) # filter out scores above 0.




p_raincloud_flipped <- ggplot(abc_raincloud_df,
    aes(y = category_num, x = ABC.Score, fill = category)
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
        x = "ABC Score",
        y = NULL,
        title = NULL
    ) +
    xlim(0, 0.5) + # zoom in on the score range of interest
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

png(file.path(outputs, "plots", "ABC_score_raincloud_by_category.png"), width = 21/3, height = 8, units = "cm", res = 600)
print(p_raincloud_flipped)
dev.off()

svg(file.path(outputs, "plots", "ABC_score_raincloud_by_category.svg"),  width = (21/2) / 2.54, height = 8 / 2.54)
print(p_raincloud_flipped)
dev.off()






#### Bar plot + raincloud plot ####

# Plot a grid with venn diagram on top and raincloud plot on the bottom, with proper sizing
combined_width_cm <- 21/3
combined_height_cm <- 2 * combined_width_cm
png(file.path(outputs, "plots", "ABC_bar_and_raincloud_stacked.png"), width = combined_width_cm, height = combined_height_cm, units = "cm", res = 600)
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 2, ncol = 1, heights = unit(c(1, 1), "null"))))
print(p_stacked_bar, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_raincloud_flipped, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
upViewport()
dev.off()



# Calculate wilcoxon test for score differences between categories for scores >0.015, and store results in a data frame
wilcox_0_1 <- wilcox.test(ABC.Score ~ category, data = filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(0, 1)))
wilcox_0_2 <- wilcox.test(ABC.Score ~ category, data = filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(0, 2)))
wilcox_1_2 <- wilcox.test(ABC.Score ~ category, data = filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(1, 2)))

# Store results in a data frame
wilcox_results <- data.frame(
    comparison = c("0 vs 1", "0 vs 2", "1 vs 2"),
    p_value = c(wilcox_0_1$p.value, wilcox_0_2$p.value, wilcox_1_2$p.value),
    category  = c(
        0, # between category 0 and 1
        1, # between category 0 and 2
        2 # between category 1 and 2
    ),
    median = c(
        median(filter(abc_enhancers_df, ABC.Score > 0.015, category == 0)$ABC.Score),
        median(filter(abc_enhancers_df, ABC.Score > 0.015, category == 1)$ABC.Score),
        median(filter(abc_enhancers_df, ABC.Score > 0.015, category == 2)$ABC.Score)
    ),
    number_of_pairs = c(
        nrow(filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(0, 1))),
        nrow(filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(0, 2))),
        nrow(filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(1, 2)))
    )
) 

print(wilcox_results)

# Save results as csv
write.csv(wilcox_results, file.path(outputs, "ABC_score_category_wilcox_results_gt_0.015.csv"), row.names = FALSE)


### Raindrop with loci associated enhancers ####

abc_enhancers_df <- as.data.frame(abc_loci_enh_gr)

category_palette <- c("0" =  "#D9A60D", "1" = "#4E7DD9", "2" =  "#143159")

abc_raincloud_df <- abc_enhancers_df %>%
    filter(!is.na(category), !is.na(ABC.Score)) %>%
    mutate(
        category = factor(as.character(category), levels = c("0", "1", "2")),
        category_num = c("0" = 1, "1" = 2, "2" = 3)[as.character(category)] |> as.numeric()
    ) 
    # filter(ABC.Score > 0.1) # filter out scores above 0.




p_raincloud_flipped <- ggplot(abc_raincloud_df,
    aes(y = category_num, x = ABC.Score, fill = category)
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
        x = "ABC Score",
        y = NULL,
        title = NULL
    ) +
    xlim(0, 0.5) + # zoom in on the score range of interest
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

png(file.path(outputs, "plots", "ABC_score_LOCI-associated_raincloud_by_category.png"), width = 21/3, height = 8, units = "cm", res = 600)
print(p_raincloud_flipped)
dev.off()
svg(file.path(outputs, "plots", "ABC_score_LOCI-associated_raincloud_by_category.svg"), width = (21/3) / 2.54, height = 8 / 2.54)
print(p_raincloud_flipped)
dev.off()



# Calculate wilcoxon test for score differences between categories for scores >0.015, and store results in a data frame
wilcox_0_1 <- wilcox.test(ABC.Score ~ category, data = filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(0, 1)))
wilcox_0_2 <- wilcox.test(ABC.Score ~ category, data = filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(0, 2)))
wilcox_1_2 <- wilcox.test(ABC.Score ~ category, data = filter(abc_enhancers_df, ABC.Score > 0.015, category %in% c(1, 2)))

# Store results in a data frame
wilcox_results <- data.frame(
    comparison = c("0 vs 1", "0 vs 2", "1 vs 2"),
    p_value = c(wilcox_0_1$p.value, wilcox_0_2$p.value, wilcox_1_2$p.value),
    category  = c(
        0, # between category 0 and 1
        1, # between category 0 and 2
        2 # between category 1 and 2
    ),
    median = c(
        median(filter(abc_enhancers_df, category == 0)$ABC.Score),
        median(filter(abc_enhancers_df, category == 1)$ABC.Score),
        median(filter(abc_enhancers_df, category == 2)$ABC.Score)
    ),
    number_of_pairs = c(
        nrow(filter(abc_enhancers_df, category %in% c(0, 1))),
        nrow(filter(abc_enhancers_df, category %in% c(0, 2))),
        nrow(filter(abc_enhancers_df, category %in% c(1, 2)))
    )
) 

print(wilcox_results)

# Save results as csv
write.csv(wilcox_results, file.path(outputs, "ABC_score_LOCI-associated_category_wilcox_results.csv"), row.names = FALSE)

# Filter BDNF enh which have p-val < 0.05
bdnf_enh <- bdnf_enh[bdnf_enh$empP_median_twoTailed < 0.05]

# Add a column to abc_loci_enh_gr indicating whether the enhancer is in the BDNF example or not, based on overlap with bdnf_enh
abc_loci_enh_gr$BDNF_example <- as.logical(overlapsAny(abc_loci_enh_gr, bdnf_enh))

abc_raincloud_df$BDNF_example <- abc_loci_enh_gr$BDNF_example


### Prepare for supplemental
# Convert GRanges to data frame and prepare for Excel export
abc_excel_df <- as.data.frame(abc_loci_enh_gr) %>%
    dplyr::select(seqnames, start, end, TargetGene, ensembl_id, ABC.Score, category) %>%
    dplyr::mutate(
        enhancer_location = paste0(seqnames, ":", start, "-", end),
        .before = seqnames
    ) %>%
    dplyr::select(-seqnames, -start, -end) %>%
    dplyr::rename(
        "Enhancer Location" = enhancer_location,
        "Target Gene" = TargetGene,
        "Ensembl ID" = ensembl_id,
        "ABC Score" = ABC.Score,
        "GRB model category" = category
    )

# Write to csv
write.csv(abc_excel_df, file.path(outputs, "ABC_enhancers_supplemental.csv"), row.names = FALSE)