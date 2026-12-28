#!/usr/bin/env bash
# Downloads the per-SNP cS2G scores (UK Biobank SNP set; Gazal et al. 2022, Zenodo record 7754032)
# (score files and the allsnps.txt.gz index) used by build_alsheik_method_links.R.
# Usage: cd <project_dir> && bash src/analysis/figure7_scripts/cS2G_download.sh
set -euo pipefail
inputs="data/analysis/figure7/inputs"
mkdir -p "$inputs"
cd "$inputs"
wget -q "https://zenodo.org/records/7754032/files/cS2G_UKBB.zip?download=1" -O cS2G_UKBB.zip
unzip -q -o cS2G_UKBB.zip -x "__MACOSX/*"
sha256sum cS2G_UKBB.zip > cS2G_UKBB.zip.sha256
