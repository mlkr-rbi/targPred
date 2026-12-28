# Analysis Notes

This document summarizes the active downstream analyses that use intermediate or final outputs from the core targPred workflow. Each analysis has a corresponding source directory under `src/analysis/` and writes analysis-specific results under `data/analysis/`.

The non-coding gene analysis is not part of the current documented workflow.

## Common Inputs From Core

| Name | Type | Description | Location |
|---|---|---|---|
| `loci_in_GRBs.df.csv` | CSV | Core table of GWAS loci that overlap GRBs, with SNP, trait, LD block, GWAS gene, and GRB target gene annotations. | `data/processed/` |
| `GRBs_with_targets.gr.rds` | RDS / GRanges | GRB intervals with target gene metadata. | `data/processed/` |
| `<byGRB_name>` | RDS / list | by-GRB object containing genes, enhancers, and empP information for GRBs. | `data/processed/` |
| `gwas_associations.csv` | CSV | GWAS associations after core processing and LD block assignment. | `data/outputs/` |
| `web_table.csv` | CSV | Core web/output table used for summary counts. | `data/outputs/` |

## 1. Figure 1 (Crude Numbers)

**Goal:** Combine loci in GRBs with enhancer-promoter links to summarize disease-associated EP links for GRB targets and bystander genes.

**Code directory:** `src/analysis/figure1_scripts/`

**Data directory:** `data/analysis/crude_numbers/`

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `<byGRB_name>` | RDS / list | by-GRB object from the core pipeline. | `data/processed/` |
| `GRBs_with_targets.gr.rds` | RDS / GRanges | GRB target annotations from the core pipeline. | `data/processed/` |
| `empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr*.txt` | Text files | Chromosome-level empP files. | `data/processed/<empP_dir>/` |
| `gwas_associations.csv` | CSV | Core GWAS association output. | `data/outputs/` |
| `web_table.csv` | CSV | Core web/output table used for summary counts. | `data/outputs/` |
| `TSSs.perTranscript.gr.rds` | RDS / GRanges | Transcript-level TSS ranges. | `data/inputs/` |
| `fantom5.enhancers.tpm.pooled.gr.rds` | RDS / GRanges | FANTOM5 enhancer expression object. | `data/inputs/` |
| `promoter_cage_tpm_df_fixed_pooled.rds` | RDS / data frame | Promoter expression matrix. | `data/inputs/` |

### Outputs

| Name | Type | Description | Location |
|---|---|---|---|
| `EP_dist_df.csv` | CSV | Enhancer-promoter distance table. | `data/analysis/crude_numbers/outputs/` |
| `loci_EP.csv` | CSV | Unlisted by-GRB enhancer-promoter table with empP values, distance bins, cumulative enhancer counts per gene and target/bystander labels. | `data/analysis/crude_numbers/outputs/` |
| `crude_numbers.txt` | Log file | Crude-number log, including the ring counts of Fig. 1A ("Inner/Middle/Outer ring" lines). | `data/processed/logs/` |
| `number_of_enhancers_cumulative_binned_distance_target_gene_test.csv` | CSV | One-sided Wilcoxon test per distance bin (bystander < target); numbers behind Fig. 1C. | `data/analysis/crude_numbers/outputs/` |
| `nested_pie_plot_white_v1.svg`, `number_of_enhancers_cumulative_binned_distance_target_gene_v7.svg` | SVG | Unedited production plots (before the manual edits of the published figure). | `data/analysis/crude_numbers/outputs/` |
| `fig1a_published_style.{pdf,png,svg,rds}` | Figure / RDS | Fig. 1A. | `data/analysis/crude_numbers/outputs/` |
| `fig1bc_published_style.{pdf,png,svg,rds}` | Figure / RDS | Fig. 1B and 1C. | `data/analysis/crude_numbers/outputs/` |
| `fig1_combined.{pdf,png,svg}` | Figure | Fig. 1 (A, B, C). | `data/analysis/crude_numbers/outputs/` |

### Key Steps

1. `loci_EP_counts.R` generates `loci_EP.csv`, an unlisted by-GRB table of disease-associated enhancer-promoter pairs. Multiple testing correction is applied within each GRB (BH); pairs with adjusted p < 0.05 are significant. Pairs are binned by enhancer-TSS distance and counted cumulatively per gene and bin.
2. `crude_numbers_manuscript_plots.R` computes the summary counts from `web_table.csv` and writes the ring counts to `crude_numbers.txt`. It runs the Wilcoxon test per distance bin and draws the unedited plots. Transcripts with zero promoter expression across samples are excluded.
3. `generate_fig1a.R` reads the ring counts from `crude_numbers.txt` and draws Fig. 1A, reproducing the manual edits of the published panel (legend labels, call-outs).
4. `generate_fig1bc.R` reads `loci_EP.csv` with the same data preparation and Wilcoxon test as step 2 and draws Fig. 1B and 1C (1-10<sup>3</sup> bin dropped, `*` where p < 0.05, n per box in the 1C table).
5. `generate_fig1.R` assembles the three panels into Fig. 1.


## 2. Figure 4A (Long-range regulation of disease traits)

**Goal:** For each GWAS trait, test whether enhancer-gene pairs with the enhancer inside a GRB span longer distances than pairs outside GRBs, and show the top 30 disease traits.

**Code directory:** `src/analysis/figure4_scripts/figure4a/`

**Data directory:** `data/analysis/figure4/figure4a/`

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `gwas_associations.csv` | CSV | Core GWAS association table (SNPs, LD blocks, mapped traits). | `data/outputs/` |
| `gwas-efo-trait-mappings.tsv` | TSV | GWAS Catalog trait-to-EFO mapping. | `data/inputs/GWAS_2026/` |
| `empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr*.txt` | Text files | Chromosome-level empP files (all enhancer-transcript pairs, chr1-22). | `data/processed/empP/` |
| `GRBs_with_targets.gr.rds` | RDS / GRanges | GRB intervals. | `data/processed/` |
| `production_fig4a_traits.tsv`, `production_trait_info_with_categories.csv` | TSV / CSV | Optional: production per-trait results, only used by `write_analysis_log.R` for the comparison with the published run. | `data/analysis/figure4/figure4a/inputs/` |

### Outputs

All outputs are in `data/analysis/figure4/figure4a/outputs/`.

| Name | Type | Description |
|---|---|---|
| `trait_info_with_categories.csv`, `efo_category_cache.tsv` | CSV / TSV | Trait EFO IDs and categories (DISEASE / PROPERTY / INFORMATION); OLS query cache. |
| `empP_pairs.rds` | RDS | Cache of all empP pairs with distance and enhancer GRB status (rebuilt when deleted). |
| `in_vs_out_grb_median_test.tsv` | TSV | Per-trait counts, medians and Wilcoxon p, inside vs outside GRBs. |
| `traits_all.tsv`, `traits_p001.tsv` | TSV | Per-trait results with BH-adjusted p and category, all pairs (used for the figure) and the empP < 0.001 sensitivity set. |
| `summary.tsv` | TSV | Tested / significant / longer-in-GRB counts. |
| `fig4a_all_top30.{tsv,pdf,png,svg}` | TSV / Figure | Fig. 4A: top 30 disease traits by BH-adjusted p, bar = median distance in GRB - out of GRB. |
| `fig4a_all_top30_efo_groups.tsv` | TSV | EFO check of the colour groups. |
| `analysis_log.txt` | Log file | Counts quoted in Results 2.3. |

### Key Steps

1. `trait_categories.R` maps traits to EFO IDs and categorises them by ontology ancestry (OLS, obsolete terms followed to their replacement). Same logic as the production `extracting_per_trait_data.R`.
2. `lrr_wilcox.R` (or `lrr_setting.slurm`) assigns each trait's SNP rows to the enhancers their LD block overlaps and takes all empP pairs of these enhancers. It runs a two-sided Wilcoxon rank-sum test of enhancer-gene distance (inside vs outside GRB) per trait, applies BH over the unique tests (one per trait) and then joins the categories.
3. `generate_fig4a.R` selects the top 30 DISEASE traits by adjusted p and draws the panel. Colour groups: published assignment, then keyword rule.
4. `efo_groups_all.py` checks the groups against EFO ancestry (cancer, immune, asthma, metabolic, psychiatric, other). Run `generate_fig4a.R` again to add the check to the table.
5. `write_analysis_log.R` writes the counts to `analysis_log.txt`.

No empP filter is applied (as in the production run). The production run used a trait set of 1,591 traits; this run uses all traits in `gwas_associations.csv`.


## 3. Figure 4C (Enrichment of GWAS loci in GRBs)

**Goal:** Test whether the loci of a GWAS study overlap GRBs more often than expected, by comparing the observed number of loci in GRBs with a null from 10,000 random placements of the GRBs.

**Code directory:** `src/analysis/figure4_scripts/figure4c/`

**Data directory:** `data/analysis/figure4/figure4c/` (all inputs in `inputs/`; shuffle tasks in `tasks/`; logs in `logs/`; outputs in the folder itself)

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `gwas_associations_LD_processed.csv` | CSV | GWAS associations with LD blocks, November 2023 file; locus set of the published figure (`prod2023`). | `data/analysis/figure4/figure4c/inputs/` |
| `gwas_associations.csv` | CSV | Current core GWAS table; second locus set (`current`). | `data/outputs/` |
| `grb_with_targets.bed` | BED | GRB intervals (1,420 GRBs). | `data/analysis/figure4/figure4c/inputs/` |
| `hg19.chrom.sizes.noY` | Text | hg19 chromosome sizes without chrY. | `data/analysis/figure4/figure4c/inputs/` |
| `hg19_gaps.bed` | BED | hg19 assembly gaps (UCSC `gap.txt.gz`: telomeres, centromeres, heterochromatin, contig/clone gaps). | `data/analysis/figure4/figure4c/inputs/` |
| bedtools | Binary | v2.30.0; on `PATH` or set with `BEDTOOLS`. | - |

### Outputs

| Name | Type | Description |
|---|---|---|
| `loci_sets.rds` | RDS | Locus sets per study-trait (>= 30 SNPs), overlapping loci merged, with observed counts. |
| `tasks/task_*.rds` | RDS | Per-task null summaries (100 tasks x 100 shuffles). |
| `all_sets_enrichment.csv` | CSV | Every study-trait set x null model x locus set: observed, null mean/sd/max, fold enrichment, empirical p, BH. |
| `summary_by_null_and_definition.csv` | CSV | Share of significant sets and psychiatric vs other fold enrichment (Wilcoxon) per null model. |
| `fig4c_studies.csv`, `fig4c_studies_null.rds` | CSV / RDS | Values and null vectors for the studies of the figure. |
| `fig4c_final.{pdf,png,svg}` | Figure | Fig. 4C. |
| `fig4c_null_models_supp.{pdf,png}`, `fig4c_redraw_values.csv` | Figure / CSV | The three null models overlaid (supplement), with values. |
| `fig4c_gaps_chrom.*`, `fig4c_panel_*.{pdf,png}`, `fig4c_panels_bare_row.*` | Figure | Intermediate and single-panel versions. |

### Key Steps

1. `prep_loci.R` builds the locus sets per study-trait (>= 30 SNPs; loci merged within a set) and counts the loci overlapping the observed GRBs.
2. `shuffle_task.R` (array job `run.slurm`) shuffles the GRBs with `bedtools shuffle -noOverlapping` under three null models: `baseline` (as production), `gaps` (assembly gaps excluded) and `gaps_chrom` (gaps excluded, each GRB kept on its chromosome; main null). For every shuffle it counts the loci of each set overlapping the shuffled GRBs.
3. `combine.R` (`combine.slurm`) computes fold enrichment = observed / null mean, empirical p = (1 + #null >= observed) / (1 + N) and BH within each null model and locus set.
4. `generate_fig4c.R` draws the null density and the observed count for the four psychiatric studies of the published panel, under the main null.

Differences from the production run: 10,000 instead of 1,000 shuffles, observed and null from the same GWAS file, assembly gaps excluded and GRBs kept on their chromosome, BH added. The exclusion of the original GRB positions stated in the old Methods was never implemented and is not used.

## 4. Figure 5 (Validation with ClinVar and Alsheikh 2022)

**Goal:** Compare GRB target genes and GWAS-reported genes of GWAS loci with experimentally supported gene sets: ClinVar disease genes (A) and the validated GWAS genes of Alsheikh et al. 2022 (B).

**Code directory:** `src/analysis/figure5_scripts/`

**Data directory:** `data/analysis/figure5/`

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `loci_in_GRBs.df.csv` | CSV | Core SNP-trait-gene annotation table. | `data/processed/` |
| `efo_mappings.csv` | CSV | EFO-to-MONDO and related ontology mappings used for trait matching. | `data/processed/` |
| `clinvar_20260309.vcf.gz` (+ `.tbi`) | VCF | ClinVar GRCh37, release 2026-03-09, downloaded by `coding_variant_download_clinvar.sh` from `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/archive_2.0/2026/`. | `data/analysis/figure5/inputs/` |
| `Alsheikh2022_309_GWAS.xlsx` | Excel file | Validated GWAS set from Alsheikh 2022. | `data/analysis/figure5/inputs/` |

### Outputs

| Name | Type | Description | Location |
|---|---|---|---|
| `clinvar_20260309_annotated_filtered.tsv`, `..._columns.txt` | TSV / text | ClinVar variants with a disease name and the INFO fields used downstream. | `data/analysis/figure5/inputs/` |
| `clinvar_mapped_to_EFO.csv` | CSV | ClinVar rows with disease ontology IDs. | `data/analysis/figure5/outputs/` |
| `clinvar_gene_disease_mappings.csv` | CSV | ClinVar gene-disease pairs matched to traits of `loci_in_GRBs.df.csv`. | `data/analysis/figure5/outputs/` |
| `clinvar_mapping_venn_GRB_GWAS.{png,svg}` | Figure | Fig. 5A. | `data/analysis/figure5/outputs/` |
| `clinvar_supplementary_table*.csv`, `clinvar_trait_gene_table.csv`, `loci_in_GRBs_clnv.csv` | CSV | Supplementary tables (SNP-trait-gene and SNP-trait level) and the matched subset of loci. | `data/analysis/figure5/outputs/` |
| `alsheik2022_mapping_venn_GRB_GWAS.{png,svg}` | Figure | Fig. 5B. | `data/analysis/figure5/outputs/` |
| `alsheik2022_validation_df_trait_joined.csv`, `alsheik2022_supplementary_table*.csv` | CSV | Alsheikh rows joined to the loci; supplementary tables. | `data/analysis/figure5/outputs/` |
| `analysis_log.txt` | Log file | Counts from all three R scripts (appended). | `data/analysis/figure5/outputs/` |

### Key Steps

1. `coding_variant_download_clinvar.sh` downloads the ClinVar release, keeps PASS variants with a disease name and writes them as a TSV (wget, bcftools, tabix).
2. `coding_variant_processing.R` maps ClinVar diseases (CLNDISDB) to the ontology IDs of `loci_in_GRBs.df.csv`, directly and through `efo_mappings.csv`.
3. `coding_variant_analysis.R` takes the SNP-trait pairs whose trait has ClinVar genes and marks each as supported if any GRB target gene or any GWAS gene is a ClinVar gene for that trait. The Venn diagram (Fig. 5A) counts SNP-trait pairs.
4. `alsheik2022_analysis.R` joins the Alsheikh 2022 set to `loci_in_GRBs.df.csv` by SNP and trait and marks the same support (Fig. 5B).

## 5. Figure 6 (Comparison with GeneHancer, ABC and cS2G)

**Goal:** Compare targPred enhancer-gene assignments in GRBs with the scores of other enhancer-gene and SNP-gene methods. Each GeneHancer, ABC or cS2G enhancer-gene pair inside a GRB gets category 0, 1 or 2: one point if the gene is a GRB target gene, one point if an overlapping FANTOM5 enhancer has a significant link (BH p < 0.05) to the same gene.

**Code directory:** `src/analysis/figure6_scripts/`

**Data directory:** `data/analysis/figure6/`

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `GRBs_with_targets.gr.rds`, `loci_in_GRBs.df.csv`, `gwas_associations_2026.csv` | RDS / CSV | Core GRB, locus and GWAS tables. | `data/processed/` |
| `empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr*.txt` | Text files | Chromosome-level empP files. | `data/processed/empP/` |
| `genes.hg19.ensembl.rds` | RDS / GRanges | hg19 Ensembl gene annotation (symbol to Ensembl ID). | `data/inputs/` |
| `loci_EP.csv` | CSV | Loci-associated enhancer-transcript pairs from the Figure 1 analysis. | `data/analysis/crude_numbers/outputs/` |
| `AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt` | TSV | ABC predictions, Nasser et al. 2021 (hg19), downloaded by `downloading_validation_data.sh`. | `data/analysis/figure6/inputs/` |
| `GeneHancer/GeneHancer_AnnotSV_gene_association_scores_v5.16.txt`, `GeneHancer/GeneHancer_AnnotSV_hg19_v5.16.txt` | TSV | GeneHancer v5.16, available on request from the GeneHancer/GeneCards team (not redistributable). | `data/analysis/figure6/inputs/` |
| `gwas_catalog_cS2G/gwas_catalog_v1.0-associations_e100_r2021-02-25.annot` | TSV | cS2G scores for GWAS Catalog SNPs (`gwas_catalog_cS2G.zip`, Zenodo 7754032). | `data/analysis/figure6/inputs/` |
| `empP_bdnf_lrr.gr.rds`, `loci_bdnf_lrr.gr.rds` | RDS / GRanges | Enhancers and loci of the childhood obesity (BDNF) example, shown as white points; from the metabolic panel analysis (Figure 7). | `data/analysis/figure6/inputs/` |

### Outputs

All outputs are in `data/analysis/figure6/outputs/`; figures in `plots/`.

| Name | Type | Description |
|---|---|---|
| `empP_of_GRB_genes.gr.rds` | RDS / GRanges | Significant FANTOM5 enhancer-transcript pairs inside GRBs (BH per chromosome). |
| `genes_with_ensembl_ids.csv` | CSV | HGNC symbol to Ensembl gene ID. |
| `gh_enhancers_with_EP_match_all_enhancer-promoters.rds`, `gh_enhancers_with_loci_associated_EP.rds` | RDS / GRanges | GeneHancer pairs in GRBs with categories: all enhancers / loci-associated enhancers. |
| `abc_grb_with_EP_match_all_enhancer-promoters.rds`, `abc_grb_with_loci_associated_EP.rds` | RDS / GRanges | The same for ABC (intergenic class). |
| `cs2g_gr.rds` | RDS / GRanges | cS2G SNP-gene pairs of SNP-trait pairs in `loci_in_GRBs.df.csv`, with categories. |
| `plots/GH_raincloud_LOCI-associated_240_350_.{png,svg}` | Figure | Fig. 6A: GeneHancer scores > 250 by category. |
| `plots/ABC_score_LOCI-associated_raincloud_by_category.{png,svg}` | Figure | Fig. 6B: ABC scores by category. |
| `plots/GH_raincloud_BDNF.{png,svg}` | Figure | Fig. 6C: GeneHancer scores, full range, with the BDNF example enhancers. |
| `plots/cS2G_score_raincloud_by_category.{png,svg}` | Figure | Fig. 6D: cS2G scores with the BDNF example. |
| `GH_score_LOCI_wilcox_results_gt_250.csv`, `ABC_score_*wilcox_results*.csv`, `cS2G_score_category_wilcox*.csv` | CSV | Wilcoxon tests between categories. |
| `GH_loci_supplemental_table.csv`, `ABC_enhancers_supplemental.csv`, `cS2G_supplemental_table.csv` | CSV | Supplementary tables. |
| other `plots/*.png` | Figure | Overlap bar charts and all-enhancer versions (not in the manuscript). |

### Key Steps

1. `downloading_validation_data.sh` downloads the ABC predictions. GeneHancer, cS2G and the BDNF example files are placed by hand.
2. `GRB_enhancers.R` takes all FANTOM5 enhancer-transcript pairs inside GRBs, applies BH per chromosome and keeps pairs with adjusted p < 0.05.
3. `gene_ids.R` writes the symbol to Ensembl ID table from the hg19 Ensembl annotation of the core pipeline.
4. `GH_exploration.R`, `ABC_exploration.R` and `cS2G_exploration.R` assign the categories, for all GRB enhancers and for loci-associated enhancers (`loci_EP.csv`, p_adj < 0.05).
5. `GH_plots.R`, `ABC_plots.R` and `cS2G_plots.R` draw the panels and run the Wilcoxon tests.

Changes from the original scripts (2026-12-25): GRB target symbols are split on ", " (the "," split missed 111 of 1,105 target symbols in ABC and cS2G); the all-enhancer category step is active again (it was commented out, and the plot scripts read its output); the symbol-to-Ensembl table comes from the core annotation instead of a live biomaRt query; empP files are read from `data/processed/empP`.

## 6. Figure 7 (Gene counts per method for the Alsheikh 2022 validated variants)

**Goal:** For each Alsheikh 2022 validated variant that lies in a GRB, count the distinct genes that targPred, ABC, GeneHancer (score > 250) and cS2G assign to it, where the validated gene is among them.

**Code directory:** `src/analysis/figure7_scripts/`

**Data directory:** `data/analysis/figure7/`

**Run:** `cd <project_dir> && mkdir -p data/analysis/figure7/outputs/logs && sbatch src/analysis/figure7_scripts/run_alsheik_bench.slurm` (runs the four R scripts in order).

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `Alsheikh2022_309_GWAS.xlsx` | Excel file | Validated GWAS set from Alsheikh 2022 (same file as Fig. 5). | `data/analysis/figure7/inputs/` |
| `hg38ToHg19.over.chain` | chain | UCSC liftOver chain for the hg38 positions in the workbook. | `data/analysis/figure7/inputs/` |
| `GWAS_SNPs_mart_result.csv` | CSV | GRCh37 rsID positions (BioMart), used to cross-check liftOver. | `data/analysis/figure7/inputs/` |
| `validated_rsid_grch37_lookup.tsv` | TSV | Frozen rsID position lookup from an earlier run (columns `validated_rsid`, `rsid_candidate_positions`). Never overwritten by the pipeline. | `data/analysis/figure7/inputs/` |
| `cS2G_UKBB/` | gzipped TSV | Per-SNP cS2G scores and the `allsnps.txt.gz` index (UK Biobank SNP set, Gazal et al. 2022, Zenodo 7754032), downloaded by `cS2G_download.sh`. | `data/analysis/figure7/inputs/` |
| ABC, GeneHancer files (`..._hg19_v5.16.txt`, `..._gene_association_scores_v5.16.txt`, `..._elements_v5.16.txt`) | TSV | Same sources as Fig. 6 (see section 5). | `data/analysis/figure6/inputs/` |
| `genes_with_ensembl_ids.csv` | CSV | HGNC symbol to Ensembl ID map (Fig. 6 `gene_ids.R`). | `data/analysis/figure6/outputs/` |
| `GRBs_with_targets.gr.rds` | RDS | GRBs with target gene symbols and Ensembl IDs. | `data/processed/` |

### Outputs

| Name | Type | Description | Location |
|---|---|---|---|
| `plots/alsheik_target_recovery_gene_count_heatmap_grb.{png,svg}` | Figure | Fig. 7 heatmap. | `data/analysis/figure7/outputs/` |
| `alsheik_validated_variant_coordinates.tsv`, `alsheik_coordinate_qc.tsv`, `validated_rsid_grch37_lookup.tsv` | TSV | hg19 coordinates per workbook record and their QC. | `data/analysis/figure7/outputs/` |
| `alsheik_method_gene_annotations.tsv`, `alsheik_<method>_links.tsv`, `alsheik_cS2G_variant_coordinate_qc.tsv` | TSV | Method-gene links per validated variant. | `data/analysis/figure7/outputs/` |
| `alsheik_method_coverage.tsv`, `alsheik_method_coverage_summary.tsv` | TSV | Per record and method, whether the method can evaluate the variant and why not. | `data/analysis/figure7/outputs/` |
| `alsheik_method_gene_annotations_full.tsv`, `alsheik_annotations_by_record.tsv` | TSV | Full long table, and one row per workbook record with each method's genes and a target-gene match flag. | `data/analysis/figure7/outputs/` |
| `alsheik_recovery_plot_log.txt`, `logs/` | Log files | Counts, unavailable cells and step logs. | `data/analysis/figure7/outputs/` |

### Key Steps

1. `cS2G_download.sh` downloads and unzips the UK Biobank cS2G release.
2. `prepare_alsheik_coordinates.R` lifts the validated variant from hg38 over to hg19 and checks the result against the rsID lookups. If the two disagree, the variant gets no position and is left out of the position-based overlaps.
3. `build_alsheik_method_links.R` collects the genes each method assigns to the variant:
   - targPred: all target genes of the GRBs that contain the variant;
   - ABC: all elements overlapping the variant, all cell types and classes;
   - GeneHancer: overlapping elements, links with combined_score > 250;
   - cS2G: the exact rsID looked up in the cS2G index.
4. `consolidate_alsheik_annotations.R` flags whether each method assigns the validated gene. It compares Ensembl IDs, or symbols if an ID is missing.
5. `plot_alsheik_recovery.R` selects the pairs whose variant lies in a GRB and whose gene is assigned by at least one method (79). A cell shows the number of distinct genes if the validated gene is among them, otherwise 0; cells a method cannot evaluate are grey and listed in the log. Rows are grouped by assignment pattern (including unavailable) and ordered by pattern frequency. The rows are split 43/36 into two panels.

## 7. Figure 8 (BDNF and the childhood obesity loci)

**Goal:** Show the GRB around BDNF with two childhood obesity loci (rs10835310, rs7940756; GWAS genes METTL15 and LINC02758). Panel A: Hi-C contacts (HFFc6, 10 kb, KR, hg38) with LD blocks, enhancers Enh1–5, distances to the BDNF TSS and gene models. Panel B: expression of 6 promoters in FANTOM5 samples where each enhancer is inactive or active, with Bonferroni-corrected empP.

**Code directory:** `src/analysis/figure8_scripts/`.

**Data directory:** `data/analysis/figure8/`

**Run:** `cd <project_dir> && mkdir -p data/analysis/figure8/outputs/logs && sbatch src/analysis/figure8_scripts/run_figure8.slurm` (environment variables are listed in the script header). Needs plotgardener, beanplot, rtracklayer, Python with pypdf and Pillow, and poppler (`pdftotext`, `pdftocairo`).

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr11.txt` | TXT | Enhancer-promoter empP (two-tailed). | `data/processed/empP/` |
| `loci_in_GRBs.df.csv` | CSV | Core SNP-trait-gene table (obesity loci with BDNF as GRB target). | `data/processed/` |
| `fantom5.enhancers.tpm.pooled.gr.rds`, `promoter_cage_tpm_df_fixed_pooled.rds`, `TSSs.perTranscript.gr.rds` | RDS | FANTOM5 enhancer and promoter TPM (309 pooled samples), transcript TSSs. | `data/inputs/` |
| `gwas_coordinates.tsv` | TSV | GRCh37 SNP positions. | `data/inputs/1000genomes_phase3_grch37/` |
| `hg19ToHg38.over.chain` | chain | UCSC liftOver chain. | `data/analysis/figure8/inputs/` |
| `HFFc6_chr11_contacts.csv.gz`, `HFFc6_chr11_KR_weights.csv` | CSV | HFFc6 Hi-C at 10 kb (chr11:27.30–29.45 Mb, hg38): raw and KR contacts, KR weights. Frozen input from the Hi-C package. | `data/analysis/figure8/inputs/` |
| `HiC_contact_pixels.csv` | CSV | BDNF-T1 promoter-enhancer pixels and which ones get an arrow. Frozen input; only the bins and `arrow_drawn` are used. Its raw/KR columns hold fetal cortical plate values. | `data/analysis/figure8/inputs/` |
| `gene_models_hg38.csv` | CSV | hg38 exon models of the genes drawn in Panel A. Frozen input. | `data/analysis/figure8/inputs/` |

### Outputs

| Name | Type | Description | Location |
|---|---|---|---|
| `EP_family_validation.csv`, `plot_TPM.rds`, `genomic_coordinates.csv`, `GWAS_records.csv` | CSV / RDS | targPred inputs of the figure, rebuilt by `prepare_bdnf_inputs.R`. | `data/analysis/figure8/inputs/` |
| `BDNF_combined_figure.{pdf,png}` | Figure | Fig. 8 (PNG at 600 dpi). | `data/analysis/figure8/outputs/` |
| `Panel_A.pdf`, `Panel_B_layout.pdf` | Figure | Single panels. | `data/analysis/figure8/outputs/` |
| `expected_markers.csv`, `HiC_contact_pixels.csv`, `HiC_scale.csv`, `alignment.csv`, `arrow_geometry.csv` | CSV | Panel B markers per cell, HFFc6 values of the arrow pixels, colour-scale summary, and layout checks. | `data/analysis/figure8/outputs/` |

### Key Steps

1. `prepare_bdnf_inputs.R` selects:
   - the obesity loci whose GRB targets include BDNF;
   - the enhancers paired with BDNF (ENST00000356660) in empP that overlap these loci (16);
   - the empP promoters with a TSS inside these loci (6).
   It labels the enhancers inside the LD blocks of rs10835310 and rs7940756 as Enh1–5. It then writes all 96 enhancer × promoter empP values with Bonferroni correction (n = 96), the TPM matrices, the hg19/hg38 coordinates and the two GWAS records.
2. `render_panel_B.R` draws a beanplot per enhancer and promoter: log10(TPM + 1) of the promoter in samples with the enhancer inactive (grey) or active (pink). Stars mark the Bonferroni-adjusted empP.
3. `render_panel_A.R` draws the KR-normalised HFFc6 contact triangle (scale 0–200) and the GRB, LD, enhancer, distance and gene tracks, with arrows at the Enh4 and Enh5 contacts with BDNF-T1. Run it after panel B, because it aligns to panel B's cells.
4. `assemble_figure.py` merges the panels, checks the stars, arrows, labels and edges, and exports a PNG at 600 dpi.

## 8. Figure 9 (POU3F2 and the schizophrenia loci)

**Goal:** Show the GRB around POU3F2 with the schizophrenia locus rs9375031 (GWAS genes MMS22L, MIR2113 and MIR2113HG). Panel A: Hi-C contacts (fetal cortical plate, 10 kb, KR, hg38) with the LD block, enhancers Enh1–3, distances to the POU3F2 TSS and gene models. Panel B: expression of 7 promoters in FANTOM5 samples where each enhancer is inactive or active, with Bonferroni-corrected empP.

**Code directory:** `src/analysis/figure9_scripts/`.

**Data directory:** `data/analysis/figure9/`

**Run:** `cd <project_dir> && mkdir -p data/analysis/figure9/outputs/logs && sbatch src/analysis/figure9_scripts/run_figure9.slurm` (environment variables are listed in the script header). Needs the same software as Figure 8, plus GenomicFeatures, TxDb.Hsapiens.UCSC.hg38.knownGene, jsonlite and digest.

### Inputs

| Name | Type | Description | Location |
|---|---|---|---|
| `empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr6.txt` | TXT | Enhancer-promoter empP (two-tailed). | `data/processed/empP/` |
| `loci_in_GRBs.df.csv` | CSV | Core SNP-trait-gene table (schizophrenia loci with POU3F2 as GRB target; GWAS genes of all POU3F2-GRB loci). | `data/processed/` |
| `fantom5.enhancers.tpm.pooled.gr.rds`, `promoter_cage_tpm_df_fixed_pooled.rds`, `TSSs.perTranscript.gr.rds` | RDS | FANTOM5 enhancer and promoter TPM (309 pooled samples), transcript TSSs. | `data/inputs/` |
| `gwas_coordinates.tsv` | TSV | GRCh37 SNP positions (used to check `gwas_locus.csv`). | `data/inputs/1000genomes_phase3_grch37/` |
| `hg19ToHg38.over.chain` | chain | UCSC liftOver chain. | `data/analysis/figure9/inputs/` |
| `POU3F2_fetal_CP_KR_10kb_expanded.csv.gz` | CSV | Fetal cortical plate Hi-C at 10 kb (chr6:96.8–99.5 Mb, hg38): raw and KR contacts. Frozen input from the Hi-C package. | `data/analysis/figure9/inputs/` |
| `focal_contact_pixels.csv` | CSV | Hi-C pixels of the two arrows (Enh1 and Enh3 with POU3F2). Frozen input. | `data/analysis/figure9/inputs/` |
| `gwas_locus.csv`, `promoter_models.csv`, `MIR2113HG_Ensembl_GRCh38.json` | CSV / JSON | Focal GWAS record, hg38 transcript models of the 7 promoters, and the Ensembl GRCh38 model of MIR2113HG. Frozen inputs; the first two are checked against the project data by `prepare_pou3f2_inputs.R`. | `data/analysis/figure9/inputs/` |

### Outputs

| Name | Type | Description | Location |
|---|---|---|---|
| `EP_family_results.csv`, `EP_family_TPM.rds`, `enhancer_promoter_anchors.csv`, `enhancer_labels.csv`, `roster.csv`, `input_checksums.sha256` | CSV / RDS | targPred inputs of the figure, rebuilt by `prepare_pou3f2_inputs.R`. | `data/analysis/figure9/inputs/` |
| `POU3F2_schizophrenia_combined.{pdf,png}` | Figure | Fig. 9 (PNG at 600 dpi). | `data/analysis/figure9/outputs/` |
| `Panel_A.pdf`, `Panel_B.pdf`, `Panel_B_layout.pdf` | Figure | Single panels. | `data/analysis/figure9/outputs/` |
| `expected_markers.csv`, `coordinates.csv`, `MIR2113HG_exons.csv`, `panel_alignment.csv`, `arrow_geometry.csv` | CSV | Panel B markers per cell, hg19/hg38 coordinates of the drawn features, MIR2113HG exons, and layout checks. | `data/analysis/figure9/outputs/` |

### Key Steps

1. `prepare_pou3f2_inputs.R` selects:
   - the schizophrenia loci whose GRB targets include POU3F2;
   - the enhancers paired with POU3F2 (ENST00000328345) in empP that overlap these loci (Enh1–3);
   - the empP promoters of the GWAS genes reported for any locus in the POU3F2 GRB, without COQ3 (7 promoters).
   It then writes the 21 empP values with Bonferroni correction (n = 21), the TPM matrices, the significant enhancer-POU3F2 pairs (the Hi-C arrows) and the panel B layout tables.
2. `render_panel_B.R` draws a beanplot per enhancer and promoter, as in Figure 8.
3. `render_panel_A.R` draws the KR-normalised fetal cortical plate contact triangle (scale 0–100) and the GRB, LD, enhancer, distance and gene tracks (including MIR2113 and MIR2113HG), with arrows at the Enh1 and Enh3 contacts with POU3F2. Run it after panel B.
4. `assemble_figure.py` merges the panels, checks the stars, arrows and labels, and exports a PNG at 600 dpi and a standalone Panel B.
