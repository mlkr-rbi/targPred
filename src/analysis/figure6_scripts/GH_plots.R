# Fig. 6A and 6C: GeneHancer scores by category (6A: scores > 250; 6C: full range, BDNF example enhancers in white),
# Wilcoxon tests and supplementary table. Needs GH_exploration.R.
#   cd <project_dir> && Rscript src/analysis/figure6_scripts/GH_plots.R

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
f5_enhancers_fn <- file.path(outputs, "empP_of_GRB_genes.gr.rds")

# GeneHancer enhancers all enhancers
gh_enhancers_fn <- file.path(outputs, "gh_enhancers_with_EP_match_all_enhancer-promoters.rds")

# GeneHancer enhancer which overlap disease assoc loci
gh_enhancer_loci_fn <- file.path(outputs, "gh_enhancers_with_loci_associated_EP.rds")

# BDNF example files
bdnf_enh_fn <- file.path(inputs, "empP_bdnf_lrr.gr.rds")
bdnf_loci_fn <- file.path(inputs, "loci_bdnf_lrr.gr.rds")


# Load data
grb <- readRDS(grbs_with_targets_fn)
f5_enhancers <- readRDS(f5_enhancers_fn)
gh_enhancers_gr <- readRDS(gh_enhancers_fn)
gh_loci_gr <- readRDS(gh_enhancer_loci_fn)

bdnf_enh <- readRDS(bdnf_enh_fn)
bdnf_loci <- readRDS(bdnf_loci_fn)

# Filter gh_loci_gr without ensembl ids
gh_loci_gr <- gh_loci_gr[!is.na(gh_loci_gr$ensembl_gene_id)]


# Subset gh_enhancers_gr to only those that overlap with f5_enhancers
gh_enhancers_grb_overlap <- subsetByOverlaps(gh_enhancers_gr, f5_enhancers)



### Bar plot ###
# Bar plot: GH enhancers overlapping vs not overlapping F5 enhancers

gh_unique_enh  <- unique(granges(gh_enhancers_gr))
f5_unique_enh <- unique(granges(f5_enhancers))

# Use overlap-based matching because boundaries may differ between datasets
ov_venn <- findOverlaps(gh_unique_enh, f5_unique_enh)

gh_overlapping  <- unique(queryHits(ov_venn))
f5_overlapping <- unique(subjectHits(ov_venn))

# Calculate overlap counts for both GH and F5 enhancers
gh_overlap   <- length(gh_overlapping)
n_gh_only    <- length(gh_unique_enh) - gh_overlap
f5_overlap  <- length(f5_overlapping)
n_f5_only   <- length(f5_unique_enh) - f5_overlap

# Prepare data for stacked bar plot: two bars (GH, F5), each with two stacks (Only, Overlap)
bar_data <- data.frame(
    Set = rep(c("GeneHancer", "Fantom5"), each = 2),
    Status = rep(c("Do not overlap", "Overlap"), 2),
    Count = c(n_gh_only, gh_overlap, n_f5_only, f5_overlap)
)

# Set colors for stacks
bar_colors <- c("Do not overlap" = "#D9A60D", "Overlap" = "#4E7DD9")
# Plot: two bars (GH, F5), each with two stacks, reverse x axis order
p_stacked_bar <- ggplot(bar_data, aes(x = factor(Set, levels = rev(unique(Set))), y = Count, fill = Status)) +
    geom_bar(stat = "identity", width = 0.3, color = "black") +
    labs(
        x = NULL,
        y = "Count of Enhancers",
        fill = NULL,
        title = "GeneHancer vs Fantom5"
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
png(file.path(outputs, "plots", "GH_GRB_overlap_stacked_bar.png"), width = 400, height = 400)
print(p_stacked_bar)
dev.off()


### Other plots to explore the distribution of scores for GH enhancers in GRBs, split by category and GRB target status, are in GH_exploration.R

# Convert gh_enhancers_gr to data frame and use 'score' column for plotting
gh_enhancers_df <- as.data.frame(gh_enhancers_grb_overlap)
    
# Filter out genes witout ensembl ids
gh_enhancers_df <- gh_enhancers_df %>%
    filter(!is.na(ensembl_gene_id))

# Filter out rows with score == 0
gh_enhancers_df <- gh_enhancers_df %>%
    filter(score > 0)
    


### Raindrop plots ####
category_palette <- c("0" =  "#D9A60D", "1" = "#4E7DD9", "2" =  "#143159")

## all enhancers

gh_raincloud_df <- as.data.frame(gh_enhancers_df) %>%
    # Filter rows with ensembl_gene_id NA 
    filter(!is.na(ensembl_gene_id)) 


gh_raincloud_df <- gh_raincloud_df %>%
    filter(!is.na(category), !is.na(score)) %>%
    mutate(
        category = factor(as.character(category), levels = c("0", "1", "2")),
        category_num = c("0" = 1, "1" = 2, "2" = 3)[as.character(category)] |> as.numeric()
    ) 


p_raincloud_all_enh <- ggplot(
    filter(gh_raincloud_df, score > 0),
    aes(y = category_num, x = score, fill = category)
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
        size = 0.8,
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
        sec.axis = dup_axis(labels = NULL)
    ) +
    scale_fill_manual(values = category_palette, name = "Category") +
    scale_colour_manual(values = category_palette, guide = "none") +
    labs(
        x = "GeneHancer",
        y = NULL,
        title = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5, size = 12),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

png(file.path(outputs, "plots", "GH_raincloud_all_enh.png"), width = 21/2, height = 8, units = "cm", res = 600)
print(p_raincloud_all_enh)
dev.off()




## loci associated enhancers

gh_raincloud_df <- as.data.frame(gh_loci_gr) %>%
    # Filter rows with ensembl_gene_id NA 
    filter(!is.na(ensembl_gene_id)) 


gh_raincloud_df <- gh_raincloud_df %>%
    filter(!is.na(category), !is.na(score)) %>%
    mutate(
        category = factor(as.character(category), levels = c("0", "1", "2")),
        category_num = c("0" = 1, "1" = 2, "2" = 3)[as.character(category)] |> as.numeric()
    ) 

p_raincloud_flipped <- ggplot(
    filter(gh_raincloud_df, score >= 240 & score < 350),
    aes(y = category_num, x = score, fill = category)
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
        size = 0.8,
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
        x = "GeneHancer: 250-350",
        y = NULL,
        title = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5, size = 12),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

png(file.path(outputs, "plots", "GH_raincloud_LOCI-associated_240_350_.png"), width = 21/3, height = 8, units = "cm", res = 600)
print(p_raincloud_flipped)
dev.off()
svg(file.path(outputs, "plots", "GH_raincloud_LOCI-associated_240_350_.svg"), width = (21/3) / 2.54, height = 8 / 2.54)
print(p_raincloud_flipped)
dev.off()

# Wilcoxon test for score differences between categories for scores > 250


gh_loci_df <- as.data.frame(gh_loci_gr)

wilcox_0_1 <- wilcox.test(score ~ category, data = filter(gh_loci_df, score > 250, category %in% c(0, 1)))
wilcox_0_2 <- wilcox.test(score ~ category, data = filter(gh_loci_df, score > 250, category %in% c(0, 2)))
wilcox_1_2 <- wilcox.test(score ~ category, data = filter(gh_loci_df, score > 250, category %in% c(1, 2))) 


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
        median(filter(gh_loci_df, score > 250, category == 0)$score),
        median(filter(gh_loci_df, score > 250, category == 1)$score),
        median(filter(gh_loci_df, score > 250, category == 2)$score)
    ),
    number_of_pairs = c(
        nrow(filter(gh_loci_df, score > 250, category %in% c(0, 1))),
        nrow(filter(gh_loci_df, score > 250, category %in% c(0, 2))),
        nrow(filter(gh_loci_df, score > 250, category %in% c(1, 2)))
    )
) 

print(wilcox_results)

# Save results to CSV
write.csv(wilcox_results, file.path(outputs, "GH_score_LOCI_wilcox_results_gt_250.csv"), row.names = FALSE)


# Raincloud across the whole GH score range
p_raincloud_flipped <- ggplot(
    filter(gh_raincloud_df),
    aes(y = category_num, x = score, fill = category)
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
        size = 0.8,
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
        x = "GeneHancer Score",
        y = NULL,
        title = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5, size = 12),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

png(file.path(outputs, "plots", "GH_raincloud_LOCI-associated.png"), width = 21/3, height = 8, units = "cm", res = 600)
print(p_raincloud_flipped)
dev.off()




# #### Bar plot + raincloud plot ####

# # Plot a grid with venn diagram on top and raincloud plot on the bottom, with proper sizing
# combined_width_cm <- 21/3
# combined_height_cm <- 2 * combined_width_cm
# png(file.path(outputs, "plots", "GH_bar_and_raincloud_stacked.png"), width = combined_width_cm, height = combined_height_cm, units = "cm", res = 600)
# grid.newpage()
# pushViewport(viewport(layout = grid.layout(nrow = 2, ncol = 1, heights = unit(c(1, 1), "null"))))
# print(p_stacked_bar, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
# print(p_raincloud_flipped, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
# upViewport()
# dev.off()

# # Save also as svg

# # Plot a grid with venn diagram on top and raincloud plot on the bottom, with proper sizing
# combined_width_cm <- 21/3
# combined_height_cm <- 2 * combined_width_cm
# svg(
#     file.path(outputs, "plots", "GH_venn_and_raincloud_stacked.svg"),
#     width = combined_width_cm / 2.54,
#     height = combined_height_cm / 2.54
# )
# grid.newpage()
# pushViewport(viewport(layout = grid.layout(nrow = 2, ncol = 1, heights = unit(c(1, 1), "null"))))
# pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
# grid.draw(venn)
# upViewport()
# print(p_raincloud_flipped, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
# upViewport()
# dev.off()


# # Calculate wilcoxon test for score differences between categories for scores > 250
# wilcox_0_1 <- wilcox.test(score ~ category, data = filter(gh_enhancers_df, score > 250, category %in% c(0, 1)))
# wilcox_0_2 <- wilcox.test(score ~ category, data = filter(gh_enhancers_df, score > 250, category %in% c(0, 2)))
# wilcox_1_2 <- wilcox.test(score ~ category, data = filter(gh_enhancers_df, score > 250, category %in% c(1, 2)))

# # Store results in a data frame
# wilcox_results <- data.frame(
#     comparison = c("0 vs 1", "0 vs 2", "1 vs 2"),
#     p_value = c(wilcox_0_1$p.value, wilcox_0_2$p.value, wilcox_1_2$p.value),
#     category  = c(
#         0, # between category 0 and 1
#         1, # between category 0 and 2
#         2 # between category 1 and 2
#     ),
#     median = c(
#         median(filter(gh_enhancers_df, score > 250, category == 0)$score),
#         median(filter(gh_enhancers_df, score > 250, category == 1)$score),
#         median(filter(gh_enhancers_df, score > 250, category == 2)$score)
#     )
# ) 

# write.csv(wilcox_results, file.path(outputs, "GH_score_category_wilcox_results_gt_250.csv"), row.names = FALSE)



# p_raincloud_flipped_10 <- ggplot(
#     filter(gh_raincloud_df, score > 10),
#     aes(y = category_num, x = score, fill = category)
# ) +
#     geom_flat_violin(
#         orientation = "y",
#         position = position_nudge(y = 0.18),
#         adjust = 1.2,
#         trim = FALSE,
#         alpha = 0.9,
#         colour = NA
#     ) +
#     geom_point(
#         aes(y = category_num - 0.16, colour = category),
#         position = position_jitter(height = 0.05, width = 0),
#         size = 0.8,
#         shape = 16,
#         alpha = 0.45,
#         show.legend = FALSE
#     ) +
#     geom_boxplot(
#         width = 0.12,
#         outlier.shape = NA,
#         alpha = 0.7,
#         colour = "black",
#         orientation = "y"
#     ) +
#     scale_y_continuous(
#         breaks = c(1, 2, 3),
#         labels = c("Category 0", "Category 1", "Category 2"),
#         sec.axis = dup_axis(labels = NULL)
#     ) +
#     scale_fill_manual(values = category_palette, name = "Category") +
#     scale_colour_manual(values = category_palette, guide = "none") +
#     labs(
#         x = "GeneHancer Score > 10",
#         y = NULL,
#         title = NULL
#     ) +
#     theme_minimal(base_size = 10) +
#     theme(
#         legend.position = "none",
#         panel.grid.minor = element_blank(),
#         axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
#         panel.border = element_rect(colour = "black", fill = NA, size = 1),
#         axis.ticks.y.right = element_blank(),
#         axis.text.y.right = element_blank()
#     )

# png(file.path(outputs, "plots", "GH_score_raincloud_by_category_flipped_10.png"), width = 21/2, height = 8, units = "cm", res = 600)
# print(p_raincloud_flipped_10)
# dev.off()



# p_raincloud_flipped_all <- ggplot(
#     filter(gh_raincloud_df, score > 0),
#     aes(y = category_num, x = score, fill = category)
# ) +
#     geom_flat_violin(
#         orientation = "y",
#         position = position_nudge(y = 0.18),
#         adjust = 1.2,
#         trim = FALSE,
#         alpha = 0.9,
#         colour = NA
#     ) +
#     geom_point(
#         aes(y = category_num - 0.16, colour = category),
#         position = position_jitter(height = 0.05, width = 0),
#         size = 0.8,
#         shape = 16,
#         alpha = 0.45,
#         show.legend = FALSE
#     ) +
#     geom_boxplot(
#         width = 0.12,
#         outlier.shape = NA,
#         alpha = 0.7,
#         colour = "black",
#         orientation = "y"
#     ) +
#     scale_y_continuous(
#         breaks = c(1, 2, 3),
#         labels = c("Category 0", "Category 1", "Category 2"),
#         sec.axis = dup_axis(labels = NULL)
#     ) +
#     scale_fill_manual(values = category_palette, name = "Category") +
#     scale_colour_manual(values = category_palette, guide = "none") +
#     labs(
#         x = "GeneHancer Scores",
#         y = NULL,
#         title = NULL
#     ) +
#     theme_minimal(base_size = 10) +
#     theme(
#         legend.position = "none",
#         panel.grid.minor = element_blank(),
#         axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
#         panel.border = element_rect(colour = "black", fill = NA, size = 1),
#         axis.ticks.y.right = element_blank(),
#         axis.text.y.right = element_blank()
#     )

# png(file.path(outputs, "plots", "GH_score_raincloud_by_category_flipped_0.png"), width = 21/2, height = 8, units = "cm", res = 600)
# print(p_raincloud_flipped_all)
# dev.off()


### Raincloud plot for BDNF example ###

library(ggrepel)
library(RColorBrewer)

# Add one overlap column per unique BDNF enhancer plus an aggregate flag.
bdnf_unique_enh <- unique(granges(bdnf_enh))
bdnf_example_cols <- paste0("BDNF_example_", seq_along(bdnf_unique_enh))

for (i in seq_along(bdnf_unique_enh)) {
    mcols(gh_loci_gr)[[bdnf_example_cols[i]]] <- overlapsAny(gh_loci_gr, bdnf_unique_enh[i])
}

gh_loci_gr$BDNF_example_any <- apply(
    as.data.frame(mcols(gh_loci_gr)[, bdnf_example_cols, drop = FALSE]),
    1,
    any
)

# Build a readable label: "Enh N [+ Enh M ...] - symbol" for rows that hit at least one BDNF enhancer.
local({
    flags_df <- as.data.frame(mcols(gh_loci_gr)[, bdnf_example_cols, drop = FALSE])
    enh_str  <- apply(flags_df, 1, function(row) {
        idx <- which(row)
        if (length(idx) == 0L) return(NA_character_)
        paste(paste0("Enh ", idx), collapse = " + ")
    })
    mcols(gh_loci_gr)$BDNF_example_label <<- ifelse(
        is.na(enh_str),
        NA_character_,
        paste0(enh_str, " - ", gh_loci_gr$symbol)
    )
})




gh_raincloud_df <- as.data.frame(gh_loci_gr) %>%
    # Filter rows with ensembl_gene_id NA 
    filter(!is.na(ensembl_gene_id)) 


color_pink <- brewer.pal(8, "PiYG")

gh_raincloud_df <- gh_raincloud_df %>%
    filter(!is.na(category), !is.na(score)) %>%
    mutate(
        category = factor(as.character(category), levels = c("0", "1", "2")),
        category_num = c("0" = 1, "1" = 2, "2" = 3)[as.character(category)] |> as.numeric(),
        bdnf_color = dplyr::case_when(
            BDNF_example_1                       ~ color_pink[1],
            BDNF_example_3 & BDNF_example_4      ~ color_pink[3],
            BDNF_example_5                       ~ color_pink[5],
            TRUE                                 ~ NA_character_
        )
    ) 



p_raincloud_bdnf <- ggplot(
    filter(gh_raincloud_df, score > 0),
    aes(y = category_num, x = score, fill = category)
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
        size = 0.8,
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
        sec.axis = dup_axis(labels = NULL)
    ) +
    scale_fill_manual(values = category_palette, name = "Category") +
    scale_colour_manual(values = category_palette, guide = "none") +
    labs(
        x = "GeneHancer Scores",
        y = NULL,
        title = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

png(file.path(outputs, "plots", "GH_raincloud_BDNF.png"), width = 21/3, height = 8, units = "cm", res = 600)
print(p_raincloud_bdnf)
dev.off()

svg(file.path(outputs, "plots", "GH_raincloud_BDNF.svg"), width = (21/3) / 2.54, height = 8 / 2.54)
print(p_raincloud_bdnf)
dev.off()



p_raincloud_bdnf_colored <- ggplot(
    filter(gh_raincloud_df, score > 0),
    aes(y = category_num, x = score, fill = category)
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
        size = 0.8,
        shape = 16,
        alpha = 0.45,
        show.legend = FALSE
    ) +
    geom_point(
        data = ~ dplyr::filter(.x, BDNF_example_any),
        aes(y = category_num - 0.16, fill = I(bdnf_color)),
        position = position_jitter(height = 0.1, width = 0),
        size = 2,
        shape = 21,
        stroke = 0.45,
        colour = "black",
        alpha = 1,
        show.legend = FALSE
    ) +
    geom_text_repel(
        data = ~ dplyr::filter(.x, BDNF_example_any),
        aes(y = category_num - 0.16, label = symbol),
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
        labels = c("0", "1", "2"),
        sec.axis = dup_axis(labels = NULL)
    ) +
    scale_fill_manual(values = category_palette, name = "Category") +
    scale_colour_manual(values = category_palette, guide = "none") +
    labs(
        x = "GeneHancer Scores",
        y = NULL,
        title = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0.5, size = 12),
        panel.border = element_rect(colour = "black", fill = NA, size = 1),
        axis.ticks.y.right = element_blank(),
        axis.text.y.right = element_blank()
    )

# png(file.path(outputs, "plots", "GH_raincloud_BDNF_colored.png"), width = 21/2, height = 8, units = "cm", res = 600)
# print(p_raincloud_bdnf_colored)
# dev.off()

# svg(file.path(outputs, "plots", "GH_raincloud_BDNF_colored.svg"), width = (21/2) / 2.54, height = 8 / 2.54)
# print(p_raincloud_bdnf_colored)
# dev.off()


# Standalone legend-only plot for highlighted BDNF enhancer groups.
highlight_legend_df <- data.frame(
    enhancer_group = factor(c("Enh1", "Enh3 + Enh4", "Enh5"), levels = c("Enh1", "Enh3 + Enh4", "Enh5")),
    x = 1:3,
    y = 1
)

highlight_legend_palette <- c(
    "Enh1" = color_pink[1],
    "Enh3 + Enh4" = color_pink[3],
    "Enh5" = color_pink[5]
)

# Build a temporary plot, extract only its legend, and draw that legend to SVG.
p_bdnf_highlight_legend_tmp <- ggplot(
    highlight_legend_df,
    aes(x = x, y = y, fill = enhancer_group)
) +
    geom_point(shape = 21, size = 3.2, colour = "black") +
    scale_fill_manual(values = highlight_legend_palette, name = "Highlighted Enhancers", drop = FALSE) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.2, colour = "black"))) +
    theme_void() +
    theme(legend.position = "right")

bdnf_highlight_legend_grob <- cowplot::get_legend(p_bdnf_highlight_legend_tmp)

# svg(file.path(outputs, "plots", "GH_raincloud_BDNF_highlight_legend.svg"), width = 6 / 2.54, height = 4 / 2.54)
# grid.newpage()
# grid.draw(bdnf_highlight_legend_grob)
# dev.off()

# Prepare supplemental table from GH loci data
gh_loci_supplemental <- as.data.frame(gh_loci_gr) %>%
    dplyr::select(seqnames, start, end, symbol, ensembl_gene_id, score, category) %>%
    dplyr::mutate(
        enhancer_location = paste0(seqnames, ":", start, "-", end),
        .before = seqnames
    ) %>%
    dplyr::select(-seqnames, -start, -end) %>%
    dplyr::rename(
        "Enhancer Location" = enhancer_location,
        "Target Gene" = symbol,
        "Ensembl ID" = ensembl_gene_id,
        "GeneHancer Score" = score,
        "GRB model category" = category
    )

# Write to CSV file
write.csv(gh_loci_supplemental, file.path(outputs, "GH_loci_supplemental_table.csv"), row.names = FALSE)



