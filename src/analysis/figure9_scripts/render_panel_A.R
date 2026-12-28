# Fig. 9 Panel A (POU3F2 and the schizophrenia loci).
# Needs expected_markers.csv from render_panel_B.R in the output directory.
# Usage: cd <project_dir> && Rscript src/analysis/figure9_scripts/render_panel_A.R data/analysis/figure9/outputs
# POU3F2 Panel A with aligned genomic tracks and contact arrows.
inputs <- "data/analysis/figure9/inputs"
out <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE)
pink <- RColorBrewer::brewer.pal(8,"PiYG")[1]
suppressPackageStartupMessages({
  library(plotgardener); library(rtracklayer); library(GenomicFeatures)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
})
chr <- "chr6"; lo <- 96800000L; hi <- 99500000L; res <- 10000L
cells <- read.csv(file.path(out,"expected_markers.csv"))
panel_scale <- 1.43
panel_offset <- .35
left <- (min(cells$x0)-panel_offset)/panel_scale
right <- (max(cells$x1)-panel_offset)/panel_scale
span <- right-left
w <- 4.42; h <- 4.36; baseline <- 2.02
triangle_height <- span/2+.025
track_label_x <- left-.13
stopifnot(right<w,track_label_x+.045<left,baseline>triangle_height)
write.csv(data.frame(left,right,panel_scale,panel_offset,track_label_x),
          file.path(out,"panel_alignment.csv"),row.names=FALSE)
xp <- function(pos) left+span*(pos-lo)/(hi-lo)
compact_y <- function(y) ifelse(y>2.115,2.115+(y-2.115)*.82,y)
grid_text <- function(s,x,y,size=6,col="black",bold=FALSE,rot=0) {
  grid::grid.text(s,grid::unit(x,"in"),grid::unit(h-compact_y(y),"in"),rot=rot,
                  gp=grid::gpar(fontsize=size,col=col,fontface=if(bold)"bold" else "plain"))
}
seg <- function(x0,x1,y0,y1=y0,col,lwd=.6) {
  grid::grid.segments(grid::unit(x0,"in"),grid::unit(h-compact_y(y0),"in"),
                      grid::unit(x1,"in"),grid::unit(h-compact_y(y1),"in"),gp=grid::gpar(col=col,lwd=lwd))
}
chain <- import.chain(file.path(inputs,"hg19ToHg38.over.chain"))
ep <- read.csv(file.path(inputs,"EP_family_results.csv"))
counts <- read.csv(file.path(inputs,"focal_contact_pixels.csv"))
anchors <- read.csv(file.path(inputs,"enhancer_promoter_anchors.csv"))
r <- read.csv(file.path(inputs,"gwas_locus.csv"))
stopifnot(nrow(r)==1L, r$Study_accession=="GCST008595", r$SNP=="rs9375031",
          r$Mapped_trait=="schizophrenia", r$P_value==4e-15, r$source_record_id==640909L,
          r$trait_design=="cross-trait", r$GRB_position=="chr6:97886552-99696140",
          r$Locus_position=="chr6:98310291-98546547",
          grepl("MIR2113HG",r$original_gene_biotypes,fixed=TRUE))
r$GWAS_genes <- "RP11-436D23.1, MMS22L, MIR2113"

enh <- c(anchors$enhancer_hg19[match(counts$pair_id,anchors$pair_id)],
         setdiff(unique(ep$enhancer),anchors$enhancer_hg19))
labels <- read.csv(file.path(inputs,"enhancer_labels.csv"))
ids <- labels$display_label[match(enh,labels$hg19)]
stopifnot(identical(ids,c("Enh1","Enh3","Enh2")))
old <- c(r$GRB_position,r$Locus_position,paste0("chr6:",r$SNP_position),enh,
         unique(anchors$TSS_hg19),"chr6:98472407-98472497")
rg <- GRanges(ifelse(grepl("-",old,fixed=TRUE),old,paste0(old,"-",sub(".*:","",old))))
strand(rg)[7:8] <- "+"
lift <- liftOver(rg,chain)
g <- unlist(lift,use.names=FALSE)
stopifnot(all(lengths(lift)==1L),all(width(g)==width(rg)),all(seqnames(g)==chr),
          all(strand(g)==strand(rg)),all(start(g)>lo),all(end(g)<=hi),identical(overlapsAny(g[3:6],g[2]),c(TRUE,TRUE,FALSE,TRUE)),
          start(g)[3]==97968029L,start(g)[2]==97862415L,end(g)[2]==98098671L,
          start(g)[1]==97438676L,end(g)[1]==99248264L,
          all(overlapsAny(g[2],g[1])),
          identical(as.character(g[4:5]),anchors$enhancer_hg38[match(counts$pair_id,anchors$pair_id)]),
          start(g)[7]==98834574L)
write.csv(data.frame(feature=c("GRB","GWAS LD",r$SNP,ids,"Tested CAGE TSS","MIR2113 miRNA annotation"),
                     hg19=old,hg38=as.character(g)),file.path(out,"coordinates.csv"),row.names=FALSE)
s <- read.csv(file.path(inputs,"POU3F2_fetal_CP_KR_10kb_expanded.csv.gz"))
es <- (start(g)[4:5]-1L)%/%res*res; ps <- (start(g)[7]-1L)%/%res*res
stopifnot(all((end(g)[4:5]-1L)%/%res*res==es))
for(i in 1:2) {
 target <- subset(s, bin1_start==es[i] & bin2_start==ps)
 stopifnot(counts$enhancer_bin[i]==paste0(chr,":",es[i],"-",es[i]+res),
         counts$promoter_bin[i]==paste0(chr,":",ps,"-",ps+res),nrow(target)==1L,
         target$raw==counts$raw[i],abs(target$KR-counts$observed_KR[i])<1e-11)
}
n <- (hi-lo)/res
stopifnot(all(is.finite(s$KR)),all(s$KR>0),!anyDuplicated(s[1:2]),
    all(s$bin1_start>=lo & s$bin2_start<hi & s$bin1_start<=s$bin2_start),
    all(s$bin1_start%%res==0 & s$bin2_start%%res==0))
cap <- 100
dat <- setNames(s[c("bin1_start","bin2_start","KR")],c("6_A","6_B","counts"))
models <- read.csv(file.path(inputs,"promoter_models.csv"))
stopifnot(nrow(models)==7L,setequal(models$pid,ep$pid),length(unique(models$gene))==6L,
          all(models$hg38_ctss>lo),all(models$hg38_ctss<=hi),all(models$hg38_strand==models$tx_strand),
          all(models$tx_start>lo),all(models$tx_end<=hi))
models <- models[models$gene!="PNISR" | models$transcript_id=="ENST00000369239",]
stopifnot(nrow(models)==6L,!anyDuplicated(models$gene))
expected_strands <- c(POU3F2="+",MMS22L="-",FBXL4="-",KLHL32="+",
                      FAXC="-",PNISR="-")
stopifnot(all(models$tx_strand==unname(expected_strands[models$gene])))
db <- TxDb.Hsapiens.UCSC.hg38.knownGene
exons <- exonsBy(db,by="tx",use.names=TRUE)
# The local promoter audit links RP11-436D23.1 to ENST00000607823.
# Use the frozen Ensembl GRCh38 response for that same transcript.
source("src/analysis/figure9_scripts/gene_colors.R")
manuscript_gene_color <- function(gene) {
  if (gene=="POU3F2") grb_blue else if (gene_roles[gene]=="GWAS gene") "#62794F" else "#555555"
}
host_data <- jsonlite::fromJSON(file.path(inputs,"MIR2113HG_Ensembl_GRCh38.json"))
stopifnot(host_data$Parent=="ENSG00000271860",host_data$id=="ENST00000607823",
          host_data$assembly_name=="GRCh38",all(host_data$Exon$assembly_name=="GRCh38"),
          all(host_data$Exon$strand==1L))
host_tx <- paste(host_data$id,host_data$version,sep=".")
host <- GRanges(paste0("chr",host_data$Exon$seq_region_name),
                IRanges(host_data$Exon$start,host_data$Exon$end),strand="+")
stopifnot(min(start(host))==host_data$start,max(end(host))==host_data$end)
stopifnot(length(host)>0L,all(seqnames(host)==chr),all(strand(host)=="+"),
          min(start(host))>lo,max(end(host))<=hi)
write.csv(data.frame(transcript=host_tx,chromosome=as.character(seqnames(host)),
                     start=start(host),end=end(host),strand=as.character(strand(host))),
          file.path(out,"MIR2113HG_exons.csv"),row.names=FALSE)
models <- rbind(models,transform(models[1,],gene="MIR2113HG",strand="+",
                        modern_tx=host_tx,tx_start=min(start(host)),tx_end=max(end(host))))

draw <- function() {
pageCreate(width=w,height=h,default.units="inches",showGuides=FALSE)
params <- pgParams(chrom=chr,chromstart=lo,chromend=hi,assembly="hg38",x=left,width=span,
                   just=c("left","top"),default.units="inches")
gm <- plotHicTriangle(data=dat,params=params,norm="KR",matrix="observed",resolution=res,
                      zrange=c(0,cap),colorTrans="linear",palette=colorRampPalette(c("white",pink)),
                      y=baseline,height=triangle_height,just=c("left","bottom"))
grid::grid.force()
grid::seekViewport("hicTriangle1_inside")
arrow_geometry <- list()
for (es0 in es) {
tip <- grid::deviceLoc(grid::unit(es0+res/2,"native"),grid::unit(ps+res/2,"native"),valueOnly=TRUE)
stopifnot(abs(tip$x-xp((es0+ps+res)/2))<1e-6,
          abs(tip$y-(h-baseline+span*(ps-es0)/(2*(hi-lo))))<1e-6)
grid::seekViewport("page")
shaft_x <- tip$x+.10
shaft_y <- tip$y+.115
stopifnot(shaft_x>tip$x,shaft_y>tip$y)
arrow_geometry[[length(arrow_geometry)+1L]] <- data.frame(
  enhancer_bin_start=es0,promoter_bin_start=ps,tip_x=tip$x,tip_y=h-tip$y,
  new_shaft_x=shaft_x,new_shaft_y=h-shaft_y,old_shaft_x=tip$x-.10,old_shaft_y=h-(tip$y+.115))
grid::grid.segments(grid::unit(tip$x+.14,"in"),grid::unit(tip$y+.155,"in"),
                    grid::unit(tip$x+.028,"in"),grid::unit(tip$y+.031,"in"),
                    arrow=grid::arrow(length=grid::unit(.041,"in"),type="closed"),
                    gp=grid::gpar(col="#202020",fill="#202020",lwd=1.08))
grid::seekViewport("hicTriangle1_inside")
}
grid::seekViewport("page")
# Match the reference legend with vector swatches in the final PDF.
colors <- rev(colorRampPalette(c("white",pink))(100))
grid::grid.rect(grid::unit(rep(3.465,100),"in"),
    grid::unit(h-(.49+((seq_len(100)-.5)*.005)),"in"),
    width=grid::unit(.09,"in"),height=grid::unit(.0051,"in"),
    gp=grid::gpar(fill=colors,col=NA))
grid_text(as.character(cap),3.465,.43,8)
grid_text("0",3.465,1.06,8)
annoGenomeLabel(plot=gm,params=params,scale="Kb",fontsize=8.2,y=baseline)
blue <- grb_blue; gray <- RColorBrewer::brewer.pal(8,"Greys")[6]
bar <- function(k,y,fill,size) plotRanges(data=g[k],params=params,fill=fill,linecolor=NA,y=compact_y(y),
    height=.09*.82,boxHeight=grid::unit(size,"inches"),spaceHeight=0,collapse=TRUE,limitLabel=FALSE)
# Center the GRB and its margin label in the white row above the LD band.
grb_center <- mean(c(2.13,2.401))
grb_edges <- xp(c(start(g)[1],end(g)[1]))
grid::grid.rect(grid::unit(mean(grb_edges),"in"),grid::unit(h-compact_y(grb_center),"in"),
                width=grid::unit(diff(grb_edges),"in"),height=grid::unit(.09,"in"),
                gp=grid::gpar(fill=blue,col=NA))
bands <- rbind(LD=c(2.401,2.795), Enhancers=c(2.813,3.212),
               Distance=c(3.229,3.524), Genes=c(3.541,4.338))
for (i in seq_len(nrow(bands))) {
  grid::grid.rect(grid::unit((left+right)/2,"in"),
                  grid::unit(h-compact_y(mean(bands[i,])),"in"),
                  width=grid::unit(span,"in"),
                  height=grid::unit(diff(bands[i,])*.82,"in"),
                  gp=grid::gpar(fill="#F5F5F5",col=NA))
}
bar(2,2.56,gray,.07)
sx <- xp(start(g)[3]); seg(sx,sx,2.53,2.69,pink)
grid_text(r$SNP,sx,2.49,7,pink)
grid_text(r$GWAS_genes,xp(mean(c(start(g)[2],end(g)[2]))),2.74,6.7,gray)
for (i in seq_along(enh)) {
  xx <- xp((start(g)[3+i]+end(g)[3+i])/2)
  col <- if(i==1) pink else "#AE678D"
  bar(3+i,3.032,col,if(i<=2).065 else .043)
  seg(xx,xx,3.047,3.092,col,.55)
  grid_text(ids[i],xx,if(i==3)3.167 else 2.980,7,pink,i<=2)
}
# Nearest enhancer edges and the exact tested CAGE TSS, in hg38.
edge <- end(g)[4:5]
tss <- start(g)[7]
d_bp <- tss-edge
stopifnot(all(edge<tss),identical(as.integer(d_bp),c(945798L,648477L)))
levels <- c(3.296,3.432)
ink <- "#333333"
for (i in seq_along(edge)) {
  x0 <- xp(edge[i]); x1 <- xp(tss)
  y <- levels[i]
  seg(x0,x1,y,col=ink,lwd=.53)
  for (mark in c(x0,x1)) seg(mark,mark,y-.016,y+.016,ink,.53)
  grid_text(paste(round(d_bp[i]/1000),"kb"),mean(c(x0,x1)),y-.044,7,ink)
}
direction_mark <- function(x,y,direction,col,shaft=FALSE) {
  dx <- if(direction=="+") .009 else -.009
  if (shaft) seg(x-3*dx,x+dx,y,y,col,.85)
  grid::grid.lines(grid::unit(x+c(-dx,dx,-dx),"in"),
                   grid::unit(h-compact_y(y)+c(.013,0,-.013),"in"),
                   gp=grid::gpar(col=col,lwd=.85))
}
# The miRNA gene interval is a short positive-strand annotation, independent of CAGE eligibility.
mir <- g[8]
stopifnot(as.character(strand(mir))=="+")
seg(xp(start(mir)-1),xp(end(mir)),3.725,3.725,manuscript_gene_color("MIR2113"),.90)
seg(xp(start(mir)),xp(start(mir)),3.675,3.775,manuscript_gene_color("MIR2113"),.90)
grid_text("MIR2113",xp(mean(c(start(mir),end(mir)))),3.595,7,manuscript_gene_color("MIR2113"))
direction_mark(xp(end(mir))+.043,3.725,"+",manuscript_gene_color("MIR2113"),shaft=TRUE)
for (j in seq_len(nrow(models))) {
  m <- models[j,]
  ex <- if (m$gene=="MIR2113HG") host else exons[[m$modern_tx]]
  stopifnot(length(ex)>0L,all(seqnames(ex)==chr),all(strand(ex)==m$strand),
            min(start(ex))>lo,max(end(ex))<=hi,min(start(ex))==m$tx_start,max(end(ex))==m$tx_end)
  y <- if(m$gene=="MIR2113HG")3.975 else if(m$strand=="+")3.725 else if(m$gene=="PNISR")4.275 else 4.035
  col <- manuscript_gene_color(m$gene)
  exon_height <- if(m$gene=="MIR2113HG") .07 else .110
  seg(xp(min(start(ex))-1),xp(max(end(ex))),y,y,col,.90)
  for (k in seq_along(ex)) {
    l <- xp(start(ex)[k]-1); r <- xp(end(ex)[k])
    grid::grid.rect(grid::unit((l+r)/2,"in"),grid::unit(h-compact_y(y),"in"),
                    grid::unit(r-l,"in"),grid::unit(exon_height,"in"),gp=grid::gpar(fill=col,col=NA))
  }
  gaps <- setdiff(range(ex),reduce(ex))
  internal <- FALSE
  for (k in seq_along(gaps)) {
    l <- xp(start(gaps)[k]); r <- xp(end(gaps)[k])
    if (r-l<.031) next
    n <- ceiling((r-l)/.16)
    internal <- TRUE
    for (mid in l+(seq_len(n)-.5)*(r-l)/n) direction_mark(mid,y,m$strand,col)
  }
  if (!internal) {
    marker_x <- if (m$strand=="+") xp(max(end(ex)))+.043 else xp(min(start(ex))-1)-.043
    direction_mark(marker_x,y,m$strand,col,shaft=TRUE)
  }
  label_x <- xp(mean(c(min(start(ex)),max(end(ex)))))
  if (m$gene=="PNISR") label_x <- min(label_x,right-.16)
  grid_text(if(m$gene=="MIR2113HG") "MIR2113HG (RP11-436D23.1)" else m$gene,label_x,y-.134,7,col,bold=m$gene=="POU3F2")
}
track_centers <- c(GRB=grb_center,rowMeans(bands))
for (label in names(track_centers)) {
  grid::grid.text(label,grid::unit(track_label_x,"in"),grid::unit(h-compact_y(track_centers[label]+if(label=="Enhancers") -.055 else if(label=="Distance") .051 else 0),"in"),
                  rot=90,gp=grid::gpar(fontsize=6.0,col=ink))
}
invisible(do.call(rbind,arrow_geometry))
}
pdf(file.path(out,"Panel_A.pdf"),width=w,height=h,useDingbats=FALSE,encoding="WinAnsi.enc")
geometry <- draw()
dev.off()
write.csv(geometry,file.path(out,"arrow_geometry.csv"),row.names=FALSE)
if ("--validate-preview" %in% commandArgs(TRUE)) {
    png(file.path(out,"Panel_A_check.png"),width=w,height=h,units="in",res=600,type="cairo",bg="white")
    stopifnot(isTRUE(all.equal(draw(),geometry,tolerance=1e-6)))
    dev.off()
}
