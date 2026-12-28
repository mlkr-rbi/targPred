#!/bin/bash
# Fig. 9 (POU3F2 and the schizophrenia loci): rebuild the targPred inputs, render panels B and A, assemble and validate.
# Usage: cd <project_dir> && mkdir -p data/analysis/figure9/outputs/logs && sbatch src/analysis/figure9_scripts/run_figure9.slurm
# Environment: RSCRIPT (default Rscript), R_LIBS_USER (needs plotgardener, beanplot, rtracklayer, GenomicFeatures, TxDb.Hsapiens.UCSC.hg38.knownGene, jsonlite, digest), HIC_PYTHON (pypdf, Pillow),
#              HIC_R_PRELOAD (optional library for LD_PRELOAD, e.g. a newer libstdc++.so.6 if strawr was built with a newer gcc).
#SBATCH --job-name=figure9
#SBATCH --partition=all
#SBATCH --account=irb
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=data/analysis/figure9/outputs/logs/%x_%j.out
#SBATCH --error=data/analysis/figure9/outputs/logs/%x_%j.err
set -euo pipefail
S=src/analysis/figure9_scripts
OUT=data/analysis/figure9/outputs
mkdir -p "$OUT/logs"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export FONTCONFIG_FILE="${FONTCONFIG_FILE:-$PWD/$S/figure-fonts.conf}"
run_r() { if [[ -n ${HIC_R_PRELOAD:-} ]]; then LD_PRELOAD="$HIC_R_PRELOAD" "${RSCRIPT:-Rscript}" --vanilla "$@"; else "${RSCRIPT:-Rscript}" --vanilla "$@"; fi; }

for f in hg19ToHg38.over.chain POU3F2_fetal_CP_KR_10kb_expanded.csv.gz focal_contact_pixels.csv gwas_locus.csv promoter_models.csv MIR2113HG_Ensembl_GRCh38.json; do
    [ -s "data/analysis/figure9/inputs/$f" ] || { echo "ERROR: missing input data/analysis/figure9/inputs/$f" >&2; exit 1; }
done
echo "[$(date)] Rebuilding targPred inputs";  run_r $S/prepare_pou3f2_inputs.R
echo "[$(date)] Panel B";                     run_r $S/render_panel_B.R --combined-build "$OUT"
echo "[$(date)] Panel A";                     run_r $S/render_panel_A.R "$OUT"
echo "[$(date)] Assembling and validating";   "${HIC_PYTHON:-python3}" -B $S/assemble_figure.py "$OUT"
echo "[$(date)] Done"
