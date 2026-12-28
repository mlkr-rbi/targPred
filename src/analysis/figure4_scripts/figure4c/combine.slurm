#!/bin/bash
# Fig. 4C, step 3: combine the shuffle tasks. Submit from the project directory (see run.slurm).
#SBATCH --job-name=fig4c_combine
#SBATCH --partition=all
#SBATCH --account=irb
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/analysis/figure4/figure4c/logs/combine_%j.log
export R_LIBS_USER=${R_LIBS_USER:-/path/to/R-library}
${RSCRIPT:-Rscript} src/analysis/figure4_scripts/figure4c/combine.R
