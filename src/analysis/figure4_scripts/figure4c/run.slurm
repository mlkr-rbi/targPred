#!/bin/bash
# Fig. 4C, step 2: GRB re-shuffling, 100 tasks x 100 shuffles = 10,000 shuffles per null model.
# Requires loci_sets.rds (prep_loci.R). Submit from the project directory (the log folder must exist):
#   cd <project_dir> && mkdir -p data/analysis/figure4/figure4c/logs
#   sbatch src/analysis/figure4_scripts/figure4c/run.slurm
#   then: sbatch --dependency=afterok:<jobid> src/analysis/figure4_scripts/figure4c/combine.slurm
# Set R_LIBS_USER, RSCRIPT and BEDTOOLS for your installation.
#SBATCH --job-name=fig4c_reshuffle
#SBATCH --partition=all
#SBATCH --account=irb
#SBATCH --array=1-100%40
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=02:00:00
#SBATCH --output=data/analysis/figure4/figure4c/logs/shuffle_%A_%a.log
export R_LIBS_USER=${R_LIBS_USER:-/path/to/R-library}
${RSCRIPT:-Rscript} src/analysis/figure4_scripts/figure4c/shuffle_task.R "$SLURM_ARRAY_TASK_ID" 100
