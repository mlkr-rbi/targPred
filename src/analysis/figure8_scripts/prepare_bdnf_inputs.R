# Fig. 8 (BDNF and childhood obesity loci): rebuild the targPred inputs of the figure from the project data.
# Writes to data/analysis/figure8/inputs/:
#   EP_family_validation.csv  all empP pairs of the selected enhancers x promoters, Bonferroni over all of them
#   plot_TPM.rds              FANTOM5 enhancer TPM (Enh1-5) and promoter CAGE TPM (6 promoters), 309 pooled samples
#   genomic_coordinates.csv   GRB, LD blocks, SNPs, Enh1-5 and BDNF TSSs in hg19 and hg38
#   GWAS_records.csv          the two focal GWAS records
# The Hi-C inputs (contacts, KR weights, contact pixels, hg38 gene models) are fixed files in data/analysis/figure8/inputs.
#
# Selection:
#   loci       - loci_in_GRBs with MAPPED_TRAIT "obesity" whose GRB targets include BDNF (11 SNPs, 8 LD blocks in the 2026 data)
#   enhancers  - enhancers in an empP pair with BDNF (ENST00000356660) that overlap one of these loci (as in BDNF_expression_tissue.R, 2024)
#   promoters  - all empP promoters whose TSS lies inside one of these loci
#   Enh1-5     - selected enhancers inside the LD blocks of the focal SNPs, numbered by position
#   empP       - empP_median_twoTailed; Bonferroni over all enhancer x promoter tests (n = number of rows)
#
# Usage: cd <project_dir> && Rscript src/analysis/figure8_scripts/prepare_bdnf_inputs.R
# Inputs:
#   data/processed/empP/empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr11.txt
#   data/processed/loci_in_GRBs.df.csv
#   data/inputs/fantom5.enhancers.tpm.pooled.gr.rds, data/inputs/promoter_cage_tpm_df_fixed_pooled.rds, data/inputs/TSSs.perTranscript.gr.rds
#   data/inputs/1000genomes_phase3_grch37/gwas_coordinates.tsv   (GRCh37 SNP positions)
#   data/analysis/figure8/inputs/hg19ToHg38.over.chain

suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(rtracklayer)
})

project_dir <- getwd()
inputs <- file.path(project_dir, "data/analysis/figure8/inputs")
dir.create(inputs, recursive = TRUE, showWarnings = FALSE)

focal_snps <- c("rs10835310", "rs7940756")           # the two childhood obesity loci of the figure
bdnf_reference <- "ENSG00000176697:ENST00000356660"   # BDNF transcript used to select the enhancers
promoter_order <- c("BDNF", "KIF18A", "METTL15", "LIN7C", "LGR4")   # column order of panel B

gr <- function(x) { s <- tstrsplit(x, ":|-"); GRanges(s[[1]], IRanges(as.integer(s[[2]]), as.integer(s[[3]]))) }
chain <- import.chain(file.path(inputs, "hg19ToHg38.over.chain"))
lift_pos <- function(chr, pos) {                     # single positions; stop if a position does not map uniquely
    l <- liftOver(GRanges(chr, IRanges(pos, width = 1)), chain)
    stopifnot(all(lengths(l) == 1L))
    start(unlist(l))
}
lift_range <- function(x) { g <- gr(x); s <- lift_pos(as.character(seqnames(g)), start(g)); e <- lift_pos(as.character(seqnames(g)), end(g))
    list(text = paste0(seqnames(g), ":", s, "-", e), start = s, end = e) }

# ---- loci, enhancers, promoters -------------------------------------------------------
loci <- fread(file.path(project_dir, "data/processed/loci_in_GRBs.df.csv"))
loci <- loci[MAPPED_TRAIT == "obesity" & grepl("\\bBDNF\\b", GRB_GENES)]
ld <- unique(loci$LDblock)
message("Obesity loci with BDNF as GRB target: ", uniqueN(loci$SNPS), " SNPs, ", length(ld), " LD blocks")

empP <- fread(file.path(project_dir, "data/processed/empP/empP_CAGEenhPermissive_hg19Ens_6.4Mb_chr11.txt"))
bdnf_enh <- unique(empP[gene == bdnf_reference, enh_pos])
enhancers <- bdnf_enh[overlapsAny(gr(bdnf_enh), gr(ld))]
enhancers <- enhancers[order(start(gr(enhancers)))]
tss <- unique(empP[, .(gene, transcript_position)])
promoters <- tss[overlapsAny(GRanges("chr11", IRanges(transcript_position, width = 1)), gr(ld)), gene]
message("Selected enhancers: ", length(enhancers), "; promoters: ", length(promoters))

tx <- readRDS(file.path(project_dir, "data/inputs/TSSs.perTranscript.gr.rds"))
prom <- data.table(promoter_id = promoters, symbol = tx$external_gene_id[match(sub(".*:", "", promoters), tx$ensembl_transcript_id)],
                   tss_hg19 = tss$transcript_position[match(promoters, tss$gene)])
stopifnot(setequal(unique(prom$symbol), promoter_order))
prom <- prom[order(match(symbol, promoter_order), -tss_hg19)]        # BDNF transcripts: T1 = most upstream TSS (minus strand)
prom[, promoter_label := if (.N > 1) paste0(symbol, "-T", seq_len(.N)) else symbol, by = symbol]

# ---- enhancer labels (Enh1-5): selected enhancers in the LD blocks of the focal SNPs -------------------
focal <- unique(loci[SNPS %in% focal_snps, .(SNPS, LDblock, STUDY.ACCESSION, CHR_ID, P.VALUE, MAPPED_TRAIT, grb.coords, GRB_GENES, GWAS_GENES)])
stopifnot(nrow(focal) == length(focal_snps))
o <- findOverlaps(gr(enhancers), gr(focal$LDblock))
lab <- data.table(enhancer_hg19 = enhancers[queryHits(o)], LD_support = focal$SNPS[subjectHits(o)])
lab <- lab[, .(LD_support = paste(sort(unique(LD_support)), collapse = ";")), by = enhancer_hg19]
lab <- lab[order(start(gr(enhancer_hg19)))][, enhancer_label := paste0("Enh", .I)]
message("Labelled enhancers: ", paste(lab$enhancer_label, lab$enhancer_hg19, collapse = ", "))

# ---- EP table ------------------------------------------------------------------------------
ep <- CJ(promoter_id = prom$promoter_id, enhancer_hg19 = enhancers, sorted = FALSE)
ep <- merge(ep, empP[, .(enhancer_hg19 = enh_pos, promoter_id = gene, raw_empP = empP_median_twoTailed)],
            by = c("enhancer_hg19", "promoter_id"), all.x = TRUE)
stopifnot(!anyNA(ep$raw_empP))
ep[, bonferroni_n := .N][, adjusted_empP := pmin(1, raw_empP * bonferroni_n)][, significant := adjusted_empP < 0.05]
ep <- merge(ep, prom[, .(promoter_id, promoter_label, tss_hg19)], by = "promoter_id")
ep <- merge(ep, lab, by = "enhancer_hg19", all.x = TRUE)
ep[is.na(enhancer_label), `:=`(enhancer_label = "", LD_support = "")]
e38 <- lift_range(ep$enhancer_hg19)
ep[, enhancer_hg38 := e38$text]
ep[, `:=`(target_TSS_hg38 = NA_integer_, distance_to_TSS_bp = NA_integer_)]
b <- ep$promoter_label %like% "^BDNF"
ep[b, target_TSS_hg38 := lift_pos("chr11", tss_hg19)]
ep[b, distance_to_TSS_bp := e38$start[b] - target_TSS_hg38]
ep <- ep[order(match(promoter_label, prom$promoter_label), start(gr(enhancer_hg19)))]
ep <- ep[, .(enhancer_hg19, promoter_id, promoter_label, raw_empP, bonferroni_n, adjusted_empP, significant,
             enhancer_label, LD_support, enhancer_hg38, target_TSS_hg38, distance_to_TSS_bp)]
fwrite(ep, file.path(inputs, "EP_family_validation.csv"), quote = TRUE)
message("EP pairs: ", nrow(ep), "; significant (Bonferroni < 0.05): ", sum(ep$significant))

# ---- TPM matrices --------------------------------------------------------------------------
f5 <- readRDS(file.path(project_dir, "data/inputs/fantom5.enhancers.tpm.pooled.gr.rds"))
f5_id <- paste0(seqnames(f5), ":", start(f5), "-", end(f5))
activity <- as.matrix(mcols(f5)[match(lab$enhancer_hg19, f5_id), ])
stopifnot(!anyNA(activity))
rownames(activity) <- lab$enhancer_hg19
cage <- readRDS(file.path(project_dir, "data/inputs/promoter_cage_tpm_df_fixed_pooled.rds"))
promoter <- as.matrix(cage[prom$promoter_id, , drop = FALSE])
stopifnot(identical(colnames(activity), colnames(promoter)), !anyNA(promoter))
saveRDS(list(activity = activity, promoter = promoter, enhancers = lab$enhancer_hg19,
             promoter_id = prom$promoter_id, promoter_label = prom$promoter_label),
        file.path(inputs, "plot_TPM.rds"))

# ---- coordinates and GWAS records -----------------------------------------------------------------
snp <- fread(file.path(project_dir, "data/inputs/1000genomes_phase3_grch37/gwas_coordinates.tsv"))[refsnp_id %in% focal_snps]
focal[, snp_pos := snp$chrom_start[match(SNPS, snp$refsnp_id)]]
stopifnot(!anyNA(focal$snp_pos))
grb <- unique(focal$grb.coords); stopifnot(length(grb) == 1L)
feat <- rbind(
    data.table(feature = "GRB", hg19 = grb),
    data.table(feature = paste(focal$SNPS, "LD"), hg19 = focal$LDblock),
    data.table(feature = focal$SNPS, hg19 = paste0("chr11:", focal$snp_pos, "-", focal$snp_pos)),
    data.table(feature = lab$enhancer_label, hg19 = lab$enhancer_hg19),
    data.table(feature = prom[symbol == "BDNF", promoter_label], hg19 = paste0("chr11:", prom[symbol == "BDNF", tss_hg19], "-", prom[symbol == "BDNF", tss_hg19])))
l38 <- lift_range(feat$hg19)
feat[, `:=`(hg38 = ifelse(l38$start == l38$end, paste0("chr11:", l38$start), l38$text), start = l38$start, end = l38$end)]
fwrite(feat, file.path(inputs, "genomic_coordinates.csv"), quote = TRUE)

s38 <- lift_pos("chr11", focal$snp_pos)
gwas <- focal[, .(Chromosome = as.integer(CHR_ID), SNP = SNPS, Locus_position = LDblock, SNP_position = snp_pos, P_value = P.VALUE,
                  Mapped_trait = MAPPED_TRAIT, Study_accession = STUDY.ACCESSION, GRB_position = grb.coords,
                  GRB_targets = GRB_GENES, GWAS_genes = GWAS_GENES, inGRB = 1L)]
gwas[, SNP_hg38 := paste0("chr11:", s38)][, LD_hg38 := lift_range(Locus_position)$text]
gwas <- gwas[order(match(SNP, focal_snps))]
fwrite(gwas, file.path(inputs, "GWAS_records.csv"), quote = TRUE)
message("Wrote EP_family_validation.csv, plot_TPM.rds, genomic_coordinates.csv, GWAS_records.csv to ", inputs)
