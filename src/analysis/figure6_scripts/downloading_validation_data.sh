#!/usr/bin/env bash
# Fig. 6, step 0: download the ABC predictions (Nasser et al. 2021, hg19) used in Fig. 6B.
# The other Fig. 6 inputs are not public downloads and must be placed in data/analysis/figure6/inputs/ by hand:
#   GeneHancer/GeneHancer_AnnotSV_gene_association_scores_v5.16.txt, GeneHancer/GeneHancer_AnnotSV_hg19_v5.16.txt
#     (GeneHancer v5.16, on request from the GeneHancer/GeneCards team)
#   gwas_catalog_cS2G/gwas_catalog_v1.0-associations_e100_r2021-02-25.annot (gwas_catalog_cS2G.zip, Zenodo 7754032)
#   empP_bdnf_lrr.gr.rds, loci_bdnf_lrr.gr.rds (BDNF example of the metabolic panel, Fig. 7)
#   cd <project_dir> && bash src/analysis/figure6_scripts/downloading_validation_data.sh
set -euo pipefail
inputs="data/analysis/figure6/inputs"
mkdir -p "$inputs"
f="$inputs/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt.gz"
if [ ! -f "$f" ]; then
  wget -O "$f" "https://mitra.stanford.edu/engreitz/oak/public/Nasser2021/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt.gz"
fi
gunzip -kf "$f"
