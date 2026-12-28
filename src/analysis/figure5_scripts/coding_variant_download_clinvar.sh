#!/usr/bin/env bash
# Fig. 5A, step 1: download ClinVar (GRCh37, release 2026-03-09) and reduce it to a TSV of disease-annotated variants.
# Needs wget, bcftools and tabix.
#   cd <project_dir> && bash src/analysis/figure5_scripts/coding_variant_download_clinvar.sh
# The dated release is kept in the ClinVar archive.
set -euo pipefail
inputs_dir="data/analysis/figure5/inputs"
mkdir -p "${inputs_dir}"
url="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/archive_2.0/2026/clinvar_20260309.vcf.gz"

if [ ! -f "${inputs_dir}/clinvar_20260309.vcf.gz" ]; then
  echo "Downloading ClinVar data"
  wget -P "${inputs_dir}" "${url}" "${url}.tbi"
fi

# Keep only the INFO fields used downstream
bcftools annotate -x ^INFO/AF_ESP,^INFO/AF_EXAC,^INFO/AF_TGP,^INFO/ALLELEID,^INFO/CLNDN,^INFO/CLNDNINCL,^INFO/CLNDISDB,^INFO/CLNDISDBINCL,^INFO/CLNHGVS,^INFO/CLNREVSTAT,^INFO/CLNSIG,^INFO/CLNSIGCONF,^INFO/CLNSIGINCL,^INFO/CLNVC,^INFO/CLNVCSO,^INFO/CLNVI,^INFO/GENEINFO "${inputs_dir}/clinvar_20260309.vcf.gz" > "${inputs_dir}/clinvar_20260309_annotated.vcf"

# Keep PASS rows with a disease name (drop empty, not_provided, not_specified)
bcftools view -f . -i 'CLNDN!~"not_specified" && CLNDN!~"not_provided" && CLNDN!~"^$"' "${inputs_dir}/clinvar_20260309_annotated.vcf" > "${inputs_dir}/clinvar_20260309_annotated_filtered.vcf"

# Tab-delimited table with the required columns
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%ALLELEID\t%CLNDN\t%CLNDISDB\t%CLNHGVS\t%CLNREVSTAT\t%CLNSIG\t%CLNSIGCONF\t%CLNVC\t%CLNVI\t%GENEINFO\n' "${inputs_dir}/clinvar_20260309_annotated_filtered.vcf" > "${inputs_dir}/clinvar_20260309_annotated_filtered.tsv"

# Column names in a separate file
echo -e "CHROM\tPOS\tREF\tALT\tALLELEID\tCLNDN\tCLNDISDB\tCLNHGVS\tCLNREVSTAT\tCLNSIG\tCLNSIGCONF\tCLNVC\tCLNVI\tGENEINFO" > "${inputs_dir}/clinvar_20260309_annotated_filtered_columns.txt"
