# Fig. 9 (POU3F2 and the schizophrenia loci): rebuild the targPred inputs of the figure from the project data.
# Writes to data/analysis/figure9/inputs/:
#   EP_family_results.csv           empP of the 3 enhancers x 7 promoters, Bonferroni over the 21 tests
#   EP_family_TPM.rds               FANTOM5 enhancer TPM and promoter CAGE TPM, 309 pooled samples
#   enhancer_promoter_anchors.csv   significant enhancer - POU3F2 pairs (the two Hi-C arrows), hg19 and hg38
#   enhancer_labels.csv, roster.csv enhancer labels (Enh1-3) and promoter columns of panel B
#   input_checksums.sha256          checked by render_panel_B.R
# The Hi-C inputs (fetal cortical plate contacts, focal_contact_pixels.csv) and the annotation inputs are fixed files in data/analysis/figure9/inputs.
# gwas_locus.csv and promoter_models.csv are checked against the project data.
#
# Selection:
#   loci       - loci_in_GRBs with MAPPED_TRAIT "schizophrenia" whose GRB targets include POU3F2 (4 SNPs, 4 LD blocks)
#   enhancers  - enhancers in an empP pair with POU3F2 (ENST00000328345) that overlap one of these loci (3), Enh1-3 by position
#   promoters  - empP promoters of the GWAS genes reported for any locus in the POU3F2 GRB, without COQ3
#   empP       - empP_median_twoTailed; Bonferroni over all enhancer x promoter tests (n = 21)
#
# Usage: cd <project_dir> && Rscript src/analysis/figure9_scripts/prepare_pou3f2_inputs.R
# Inputs:
#   data/processed/empP/empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr6.txt
#   data/processed/loci_in_GRBs.df.csv
#   data/inputs/fantom5.enhancers.tpm.pooled.gr.rds, data/inputs/promoter_cage_tpm_df_fixed_pooled.rds, data/inputs/TSSs.perTranscript.gr.rds
#   data/inputs/1000genomes_phase3_grch37/gwas_coordinates.tsv   (GRCh37 SNP positions)
#   data/analysis/figure9/inputs/{hg19ToHg38.over.chain, gwas_locus.csv, promoter_models.csv, focal_contact_pixels.csv}

suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(rtracklayer)
})

project_dir <- getwd()
inputs <- file.path(project_dir, "data/analysis/figure9/inputs")

trait <- "schizophrenia"
focal_snp <- "rs9375031"                                  # locus drawn in panel A
pou3f2_reference <- "ENSG00000184486:ENST00000328345"     # POU3F2 transcript used to select the enhancers
excluded_genes <- "COQ3"           # GWAS gene of rs12197025 (social interaction measurement), not shown in the figure
candidate_id <- "TP500-04355"      # candidate identifier checked by render_panel_B.R
res <- 10000L                      # Hi-C bin size

gr <- function(x) { s <- tstrsplit(x, ":|-"); GRanges(s[[1]], IRanges(as.integer(s[[2]]), as.integer(s[[3]]))) }
chain <- import.chain(file.path(inputs, "hg19ToHg38.over.chain"))
lift_pos <- function(chr, pos) {
    l <- liftOver(GRanges(chr, IRanges(pos, width = 1)), chain)
    stopifnot(all(lengths(l) == 1L))
    start(unlist(l))
}

# ---- loci, enhancers, promoters -------------------------------------------------------
all_loci <- fread(file.path(project_dir, "data/processed/loci_in_GRBs.df.csv"))
grb_loci <- all_loci[grepl("\\bPOU3F2\\b", GRB_GENES)]
loci <- grb_loci[MAPPED_TRAIT == trait]
ld <- unique(loci$LDblock)
message(trait, " loci with POU3F2 as GRB target: ", uniqueN(loci$SNPS), " SNPs, ", length(ld), " LD blocks")

empP <- fread(file.path(project_dir, "data/processed/empP/empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr6.txt"))
pou_enh <- unique(empP[gene == pou3f2_reference, enh_pos])
enhancers <- pou_enh[overlapsAny(gr(pou_enh), gr(ld))]
enhancers <- enhancers[order(start(gr(enhancers)))]
labels <- data.table(display_label = paste0("Enh", seq_along(enhancers)), hg19 = enhancers)

tx <- readRDS(file.path(project_dir, "data/inputs/TSSs.perTranscript.gr.rds"))
gwas_genes <- setdiff(unique(trimws(unlist(strsplit(grb_loci$GWAS_GENES, ",")))), excluded_genes)
tested <- unique(empP[enh_pos %in% enhancers, .(pid = gene, ctss_hg19 = transcript_position)])
tested[, transcript_id := sub(".*:", "", pid)]
tested[, gene := tx$external_gene_id[match(transcript_id, tx$ensembl_transcript_id)]]
tested[, strand := as.character(strand(tx))[match(transcript_id, tx$ensembl_transcript_id)]]
prom <- tested[gene %in% gwas_genes]
stopifnot(all(prom[, .N, by = pid]$N == 1L))
# Columns: genes by TSS, transcripts of one gene from upstream to downstream
prom[, gene_tss := min(ctss_hg19), by = gene]
prom <- prom[order(gene_tss, ifelse(strand == "-", -ctss_hg19, ctss_hg19))]
prom[, display_label := if (.N > 1) paste0(gene, "-", seq_len(.N)) else gene, by = gene]
message("Selected enhancers: ", length(enhancers), "; promoters: ", nrow(prom), " (", paste(prom$display_label, collapse = ", "), ")")

# ---- EP table ------------------------------------------------------------------------------
ep <- CJ(enhancer = enhancers, pid = prom$pid, sorted = FALSE)
ep <- merge(ep, empP[, .(enhancer = enh_pos, pid = gene, raw = empP_median_twoTailed)], by = c("enhancer", "pid"), all.x = TRUE, sort = FALSE)
stopifnot(!anyNA(ep$raw))
n <- nrow(ep)
ep[, adjusted := pmin(1, raw * n)]
ep <- merge(ep, prom[, .(pid, gene, ctss_hg19)], by = "pid", sort = FALSE)
ep <- ep[order(match(enhancer, enhancers), match(pid, prom$pid))]
out <- ep[, .(enhancer, pid, raw = as.character(raw), origin = "targPred empP chr6", gene,
              original_n = as.character(n), original_adjusted = as.character(adjusted),
              verified_n = n, verified_adjusted = adjusted, ctss_hg19 = as.character(ctss_hg19),
              candidate = "POU3F2", candidate_id = candidate_id, trait = trait,
              loci = paste(ld[overlapsAny(gr(ld), gr(enhancers))], collapse = ";"))]
write.csv(out, file.path(inputs, "EP_family_results.csv"), row.names = FALSE)
message("EP pairs: ", n, "; significant (Bonferroni < 0.05): ", sum(ep$adjusted < 0.05))

# ---- TPM matrices --------------------------------------------------------------------------
pou <- ep[pid == pou3f2_reference][order(adjusted, start(gr(enhancer)))]
f5 <- readRDS(file.path(project_dir, "data/inputs/fantom5.enhancers.tpm.pooled.gr.rds"))
f5_id <- paste0(seqnames(f5), ":", start(f5), "-", end(f5))
activity <- as.matrix(mcols(f5)[match(pou$enhancer, f5_id), ])
stopifnot(!anyNA(activity))
rownames(activity) <- pou$enhancer
cage <- readRDS(file.path(project_dir, "data/inputs/promoter_cage_tpm_df_fixed_pooled.rds"))
promoter <- as.matrix(cage[prom$pid, , drop = FALSE])
stopifnot(identical(colnames(activity), colnames(promoter)), !anyNA(promoter))
saveRDS(list(activity = activity, promoter = promoter), file.path(inputs, "EP_family_TPM.rds"))

# ---- Hi-C anchors: significant enhancer - POU3F2 pairs ---------------------------------------
pix <- fread(file.path(inputs, "focal_contact_pixels.csv"))
sig <- pou[adjusted < 0.05]
e <- gr(sig$enhancer)
e38s <- lift_pos("chr6", start(e)); e38e <- lift_pos("chr6", end(e))
p_tss <- prom[pid == pou3f2_reference, ctss_hg19]; p38 <- lift_pos("chr6", p_tss)
ebin <- paste0("chr6:", (e38s - 1L) %/% res * res, "-", (e38s - 1L) %/% res * res + res)
pbin <- paste0("chr6:", (p38 - 1L) %/% res * res, "-", (p38 - 1L) %/% res * res + res)
anchors <- data.table(pair_id = pix$pair_id[match(paste(ebin, pbin), paste(pix$enhancer_bin, pix$promoter_bin))],
                      enhancer_hg19 = sig$enhancer, enhancer_hg38 = paste0("chr6:", e38s, "-", e38e),
                      TSS_hg19 = paste0("chr6:", p_tss), TSS_hg38 = paste0("chr6:", p38), promoter_id = pou3f2_reference)
stopifnot(!anyNA(anchors$pair_id), nrow(anchors) == nrow(pix))
fwrite(anchors, file.path(inputs, "enhancer_promoter_anchors.csv"))
fwrite(labels, file.path(inputs, "enhancer_labels.csv"))
fwrite(prom[, .(gene, transcript_id, display_label)], file.path(inputs, "roster.csv"))

# ---- check the fixed annotation inputs against the project data ------------------------------
models <- fread(file.path(inputs, "promoter_models.csv"))
stopifnot(setequal(models$pid, prom$pid))
m <- prom[match(models$pid, pid)]
stopifnot(identical(models$hg38_ctss, lift_pos("chr6", m$ctss_hg19)), identical(models$hg38_strand, m$strand), identical(models$gene, m$gene))
g <- fread(file.path(inputs, "gwas_locus.csv"))
rec <- loci[SNPS == g$SNP & STUDY.ACCESSION == g$Study_accession]
snp <- fread(file.path(project_dir, "data/inputs/1000genomes_phase3_grch37/gwas_coordinates.tsv"))[refsnp_id == focal_snp]
stopifnot(g$SNP == focal_snp, nrow(rec) == 1L, rec$P.VALUE == g$P_value, rec$MAPPED_TRAIT == g$Mapped_trait,
          rec$LDblock == g$Locus_position, rec$grb.coords == g$GRB_position, rec$GWAS_GENES == g$GWAS_genes,
          nrow(snp) == 1L, snp$chrom_start == g$SNP_position)
message("Fixed promoter_models.csv and gwas_locus.csv agree with the project data")

sums <- sapply(c("EP_family_results.csv", "EP_family_TPM.rds"), function(f) digest::digest(file = file.path(inputs, f), algo = "sha256"))
writeLines(paste0(sums, "  ", names(sums)), file.path(inputs, "input_checksums.sha256"))
message("Wrote EP_family_results.csv, EP_family_TPM.rds, enhancer_promoter_anchors.csv, enhancer_labels.csv, roster.csv to ", inputs)
