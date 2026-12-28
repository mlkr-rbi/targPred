#!/usr/bin/env bash
#SBATCH --partition=all
#SBATCH --account=irb
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
# Fig. 4A, step 2 (lrr_wilcox.R) as a SLURM job. Submit from the project directory:
#   cd <project_dir> && sbatch src/analysis/figure4_scripts/figure4a/lrr_setting.slurm
# Set R_LIBS_USER and RSCRIPT for your installation.
set -euo pipefail
export R_LIBS_USER=${R_LIBS_USER:-/path/to/R-library}
RS=${RSCRIPT:-Rscript}
"$RS" src/analysis/figure4_scripts/figure4a/lrr_wilcox.R
