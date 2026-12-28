# Fig. 4A, step 3: all enhancer-gene pairs (no empP filter; decision of 25 Nov 2026), full trait set, from the
# all-pairs table of lrr_wilcox.R (traits_all.tsv). Top 30 DISEASE traits by BH-adjusted p (21 are 0 by underflow and tie), bar = median
# distance in GRB - median distance out of GRB. Groups: published assignment, keyword rule, then EFO (efo_groups_all.py).
# Run once, then efo_groups_all.py, then again so the EFO check is added to the table.
#   cd <project_dir> && Rscript src/analysis/figure4_scripts/figure4a/generate_fig4a.R
#   -> data/analysis/figure4/figure4a/outputs/fig4a_all_top30.{tsv,png,svg,pdf}
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
D <- file.path(getwd(), "data/analysis/figure4/figure4a/outputs")

key <- function(x) { x <- tolower(trimws(x)); x <- gsub("['`’]", "_", x); x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("_+", "_", x); gsub("^_+|_+$", "", x) }

r <- unique(fread(file.path(D, "traits_all.tsv")), by = "MAPPED_TRAIT")
top <- r[category == "DISEASE"][order(p_adj)][1:30]
top[, med_diff := median_pair_dist_in_grb - median_pair_dist_out_grb]

published <- c(adult_onset_asthma = "Asthma", cancer = "Cancer", metabolic_syndrome = "Metabolic",
  prostate_cancer = "Cancer", type_2_diabetes_mellitus = "Metabolic", urinary_bladder_cancer = "Cancer",
  overnutrition = "Metabolic", allergic_disease = "Immune", ankle_injury = "Other", schizophrenia = "Psychiatric",
  bipolar_disorder = "Psychiatric", diverticular_disease = "Other", childhood_onset_asthma = "Asthma",
  clostridium_difficile_infection = "Other", substance_abuse = "Psychiatric", dupuytren_contracture = "Other",
  atopic_asthma = "Asthma", osteoarthritis = "Other", substance_related_disorder = "Psychiatric",
  acpa_positive_rheumatoid_arthritis = "Immune", pulmonary_infarction = "Other", refractive_error = "Other",
  urinary_bladder_carcinoma = "Cancer", progressive_supranuclear_palsy = "Other", ovarian_serous_carcinoma = "Cancer",
  stress_related_disorder = "Psychiatric", multiple_sclerosis = "Immune", alcohol_dependence = "Psychiatric",
  diabetic_eye_disease = "Metabolic", oral_lichen_planus = "Other")
rule <- function(t) {
  t <- tolower(t)
  if (grepl("osteoarthritis", t)) return("Other")                  # as in the published grouping
  if (grepl("asthma", t)) return("Asthma")
  if (grepl("cancer|carcinoma|tumou?r|neoplasm|melanoma|lymphoma|leukemia|glioma|sarcoma|myeloma", t)) return("Cancer")
  if (grepl("diabet|obes|metabolic|lipid|cholester|hyperten|gout|overnutrition|fatty liver", t)) return("Metabolic")
  if (grepl("schizo|bipolar|depress|autism|attention|anxiety|substance|alcohol|smok|psychiatr|mental|stress|neurotic|anorexia", t)) return("Psychiatric")
  if (grepl("arthritis|lupus|sclerosis|crohn|colitis|inflammatory bowel|psoria|allerg|celiac|thyroiditis|graves|eczema|dermatitis|immun", t)) return("Immune")
  "Other"
}
top[, k := key(MAPPED_TRAIT)]
top[, group := ifelse(k %in% names(published), published[k], vapply(MAPPED_TRAIT, rule, ""))]
top[, group_source := ifelse(k %in% names(published), "published", "keyword")]
top[, in_published_top30 := k %in% names(published)]
# EFO check (efo_groups_all.py, OLS4, obsolete terms followed to replacements): 27 of 30 groups agree. Overnutrition, obesity and
# morbid obesity are "other" in EFO; kept Metabolic by hand and drawn in italics, as overnutrition in Methods 4.7.
ef <- file.path(D, "fig4a_all_top30_efo_groups.tsv")
if (file.exists(ef)) {
  e <- fread(ef)[, .(MAPPED_TRAIT, efo_group)]
  top <- merge(top, e, by = "MAPPED_TRAIT", all.x = TRUE, sort = FALSE)
  top[, group_source := fifelse(group == efo_group, "EFO", paste0("manual (EFO: ", efo_group, ")"))]
}
italic_traits <- c("overnutrition", "diabetic eye disease", "obesity", "morbid obesity")   # EFO: not children of metabolic disease
fwrite(top[, .(MAPPED_TRAIT, EFO_ID, n_in_grb, n_out_grb, median_pair_dist_in_grb, median_pair_dist_out_grb,
               med_diff, wilcox_p_in_vs_out, p_adj, group, group_source, in_published_top30)][order(p_adj)],
       file.path(D, "fig4a_all_top30.tsv"), sep = "\t")

pal <- c(Immune = "#4c7dd9", Asthma = "#113057", Cancer = "#d93323", Metabolic = "#d9a60c",
         Psychiatric = "black", Other = "#828282")
top[, group := factor(group, levels = names(pal)[c(3, 1, 2, 4, 5, 6)])]
top[, label := MAPPED_TRAIT]
top[, label := factor(label, levels = label[order(med_diff)])]
faces <- ifelse(levels(top$label) %in% italic_traits, "bold.italic", "bold")
p <- ggplot(top, aes(x = label, y = med_diff / 1e3, fill = group)) +
  geom_col(width = 0.75) + coord_flip() +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = pal, name = NULL, drop = FALSE) +
  labs(x = NULL, y = "median distance in GRB - out of GRB (kb)",
       title = "Top 30 disease traits, all enhancer-gene pairs") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "inside", legend.position.inside = c(0.85, 0.2),
        legend.background = element_rect(fill = "white", colour = "black", linewidth = 0.3),
        axis.text.y = element_text(face = faces),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5),
        plot.title = element_text(size = 9, face = "bold"))
for (ext in c("png", "pdf")) ggsave(file.path(D, paste0("fig4a_all_top30.", ext)), p, width = 7, height = 7.5, dpi = 300)
svg(file.path(D, "fig4a_all_top30.svg"), width = 7, height = 7.5); print(p); invisible(dev.off())   # no svglite here
print(top[, .(MAPPED_TRAIT, med_diff, p_adj, group, group_source)])
