#!/bin/bash
# Fig. 8 (BDNF and childhood obesity loci): rebuild the targPred inputs, render panels B and A, assemble and validate.
# Usage: cd <project_dir> && mkdir -p data/analysis/figure8/outputs/logs && sbatch src/analysis/figure8_scripts/run_figure8.slurm
# Environment: RSCRIPT (default Rscript), R_LIBS_USER (needs plotgardener, beanplot, rtracklayer), HIC_PYTHON (pypdf, Pillow),
#              HIC_R_PRELOAD (optional library for LD_PRELOAD, e.g. a newer libstdc++.so.6 if strawr was built with a newer gcc).
#SBATCH --job-name=figure8
#SBATCH --partition=all
#SBATCH --account=irb
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=data/analysis/figure8/outputs/logs/%x_%j.out
#SBATCH --error=data/analysis/figure8/outputs/logs/%x_%j.err
set -euo pipefail
S=src/analysis/figure8_scripts
OUT=data/analysis/figure8/outputs
mkdir -p "$OUT/logs"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export FONTCONFIG_FILE="${FONTCONFIG_FILE:-$PWD/$S/figure-fonts.conf}"
run_r() { if [[ -n ${HIC_R_PRELOAD:-} ]]; then LD_PRELOAD="$HIC_R_PRELOAD" "${RSCRIPT:-Rscript}" --vanilla "$@"; else "${RSCRIPT:-Rscript}" --vanilla "$@"; fi; }

for f in hg19ToHg38.over.chain HFFc6_chr11_contacts.csv.gz HFFc6_chr11_KR_weights.csv HiC_contact_pixels.csv gene_models_hg38.csv; do
    [ -s "data/analysis/figure8/inputs/$f" ] || { echo "ERROR: missing input data/analysis/figure8/inputs/$f" >&2; exit 1; }
done
echo "[$(date)] Rebuilding targPred inputs";  run_r $S/prepare_bdnf_inputs.R
echo "[$(date)] Panel B";                     run_r $S/render_panel_B.R "$OUT"
echo "[$(date)] Panel A";                     run_r $S/render_panel_A.R "$OUT"
echo "[$(date)] Assembling and validating";   "${HIC_PYTHON:-python3}" -B $S/assemble_figure.py "$OUT"
echo "[$(date)] Done"
