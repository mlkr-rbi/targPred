#!/bin/bash
# Fig. 7: Alsheikh 2022 method annotations and gene-count heatmap (adapted from alsheik_bench/run_alsheik_benchmark_prep.sh).
# Usage: cd <project_dir> && mkdir -p data/analysis/figure7/outputs/logs && sbatch src/analysis/figure7_scripts/run_alsheik_bench.slurm
# Environment: RSCRIPT (default Rscript), R_LIBS_USER.
#SBATCH --job-name=alsheik_bench
#SBATCH --partition=all
#SBATCH --account=irb
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=data/analysis/figure7/outputs/logs/%x_%j.out
#SBATCH --error=data/analysis/figure7/outputs/logs/%x_%j.err
set -euo pipefail
RSCRIPT="${RSCRIPT:-Rscript}"
S=src/analysis/figure7_scripts

required_inputs=(
    data/analysis/figure7/inputs/Alsheikh2022_309_GWAS.xlsx
    data/analysis/figure7/inputs/hg38ToHg19.over.chain
    data/analysis/figure7/inputs/GWAS_SNPs_mart_result.csv
    data/analysis/figure7/inputs/validated_rsid_grch37_lookup.tsv
    data/analysis/figure7/inputs/cS2G_UKBB/allsnps.txt.gz
    data/processed/GRBs_with_targets.gr.rds
    data/analysis/figure6/outputs/genes_with_ensembl_ids.csv
    data/analysis/figure6/inputs/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt
    data/analysis/figure6/inputs/GeneHancer/GeneHancer_AnnotSV_hg19_v5.16.txt
    data/analysis/figure6/inputs/GeneHancer/GeneHancer_AnnotSV_gene_association_scores_v5.16.txt
    data/analysis/figure6/inputs/GeneHancer/GeneHancer_AnnotSV_elements_v5.16.txt
)
for f in "${required_inputs[@]}"; do
    [ -s "$f" ] || { echo "ERROR: required input is missing or empty: $f" >&2; exit 1; }
done
for chr in {1..22}; do
    [ -s "data/analysis/figure7/inputs/cS2G_UKBB/cS2G.${chr}.SGscore.gz" ] || { echo "ERROR: missing cS2G file for chr${chr}" >&2; exit 1; }
done
mkdir -p data/analysis/figure7/outputs/logs

echo "[$(date)] Preparing and cross-checking hg19 coordinates";  "$RSCRIPT" $S/prepare_alsheik_coordinates.R
echo "[$(date)] Building direct method-to-gene links";           "$RSCRIPT" $S/build_alsheik_method_links.R
echo "[$(date)] Consolidating detailed and per-record tables";   "$RSCRIPT" $S/consolidate_alsheik_annotations.R
echo "[$(date)] Plotting GRB gene-count heatmap";                "$RSCRIPT" $S/plot_alsheik_recovery.R
echo "[$(date)] Pipeline finished"
