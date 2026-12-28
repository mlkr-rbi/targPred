# Fig. 8 Panel A: Hi-C map (HFFc6, 10 kb, KR) of the BDNF GRB with the childhood obesity loci, enhancers and gene models (hg38).
# Run after render_panel_B.R (reads its expected_markers.csv).
# Usage: cd <project_dir> && Rscript src/analysis/figure8_scripts/render_panel_A.R data/analysis/figure8/outputs
# Final BDNF Panel A with the 10 kb native-KR HFFc6 inputs.
inputs <- "data/analysis/figure8/inputs"
out <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE)
suppressPackageStartupMessages({library(plotgardener);library(GenomicRanges)})
chr <- "chr11"; lo <- 27300000L; hi <- 29450000L; res <- 10000L
cells <- read.csv(file.path(out,"expected_markers.csv"))
scale <- 1.43; offset <- .35
left <- (min(cells$x0)-offset)/scale; right <- (max(cells$x1)-offset)/scale
span <- right-left
w <- 4.42; h <- 4.32; baseline <- 2.02
label_x <- left-.13
write.csv(data.frame(left,right,scale,offset,label_x),file.path(out,"alignment.csv"),row.names=FALSE)
xp <- function(pos) left+span*(pos-lo)/(hi-lo)
pink <- RColorBrewer::brewer.pal(8,"PiYG")[1]
blue <- "#718EA5"; sage <- "#62794F"; gray <- "#555555"; ink <- "#333333"
coord <- read.csv(file.path(inputs,"genomic_coordinates.csv"))
rownames(coord) <- coord$feature
rows <- function(key) coord[key,,drop=FALSE]
ep <- read.csv(file.path(inputs,"EP_family_validation.csv"))
genes <- read.csv(file.path(inputs,"gene_models_hg38.csv"))
gwas <- read.csv(file.path(inputs,"GWAS_records.csv"))
contacts <- read.csv(file.path(inputs,"HFFc6_chr11_contacts.csv.gz"))
weights <- read.csv(file.path(inputs,"HFFc6_chr11_KR_weights.csv"))
bins <- seq.int(lo,hi-res,by=res)
valid <- weights$bin_start[weights$valid=="True"]
stopifnot(identical(as.integer(weights$bin_start),bins),length(valid)==211L,
          !anyDuplicated(contacts[1:2]),all(contacts$bin1_start %in% bins),
          all(contacts$bin2_start %in% bins),all(contacts$bin1_start<=contacts$bin2_start))
keep <- contacts$bin1_start %in% valid & contacts$bin2_start %in% valid
stopifnot(all(is.na(contacts$KR[!keep])),all(is.finite(contacts$KR[keep])),
          all(contacts$KR[keep]>=0))
contacts <- contacts[keep,]
vals <- c(contacts$KR,rep(0,length(valid)*(length(valid)+1)/2-nrow(contacts)))
cap <- 200L
write.csv(data.frame(valid_pixels=length(vals),zeros=sum(vals==0),median=median(vals),
                     P95=unname(quantile(vals,.95)),P99=unname(quantile(vals,.99)),
                     max=max(vals),scale_max=cap,saturation_pct=100*mean(vals>cap)),
          file.path(out,"HiC_scale.csv"),row.names=FALSE)
focal <- subset(ep,promoter_label=="BDNF-T1" & significant & !is.na(enhancer_label) & enhancer_label!="")
stopifnot(setequal(focal$enhancer_label,c("Enh3","Enh4","Enh5")),all(focal$distance_to_TSS_bp>0))
ep_bin <- function(pos) as.integer((pos-1L)%/%res*res)
anchor_pairs <- do.call(rbind,lapply(seq_len(nrow(focal)),function(i) {
  e <- rows(focal$enhancer_label[i])
  data.frame(enhancer=focal$enhancer_label[i],enhancer_hg38=e$hg38,
             promoter_id=focal$promoter_id[i],TSS_hg38=focal$target_TSS_hg38[i],
             enhancer_bin=seq.int(ep_bin(e$start),ep_bin(e$end),by=res),
             promoter_bin=ep_bin(focal$target_TSS_hg38[i]),distance_bp=focal$distance_to_TSS_bp[i])
}))
ix <- match(paste(anchor_pairs$promoter_bin,anchor_pairs$enhancer_bin),
            paste(contacts$bin1_start,contacts$bin2_start))
anchor_pairs$raw <- ifelse(is.na(ix),0,contacts$raw[ix])
anchor_pairs$KR <- ifelse(is.na(ix),0,contacts$KR[ix])
frozen <- read.csv(file.path(inputs,"HiC_contact_pixels.csv"))
stopifnot(identical(anchor_pairs$enhancer_bin,frozen$enhancer_bin),
          identical(anchor_pairs$promoter_bin,frozen$promoter_bin),all(!is.na(ix)))
anchor_pairs$arrow_drawn <- frozen$arrow_drawn
stopifnot(nrow(anchor_pairs)==4L)
write.csv(anchor_pairs,file.path(out,"HiC_contact_pixels.csv"),row.names=FALSE)

compact_y <- function(y) ifelse(y>2.115,2.115+(y-2.115)*.82,y)
label <- function(s,x,y,size=6,col=ink,bold=FALSE,rot=0,just="centre") {
  grid::grid.text(s,grid::unit(x,"in"),grid::unit(h-compact_y(y),"in"),rot=rot,just=just,
                  gp=grid::gpar(fontsize=size,col=col,fontface=if(bold)"bold" else "plain"))
}
line <- function(x0,x1,y0,y1=y0,col=ink,lwd=.62) {
  grid::grid.segments(grid::unit(x0,"in"),grid::unit(h-compact_y(y0),"in"),
                     grid::unit(x1,"in"),grid::unit(h-compact_y(y1),"in"),gp=grid::gpar(col=col,lwd=lwd))
}
rect <- function(l,r,y,height,col) {
  grid::grid.rect(grid::unit((l+r)/2,"in"),grid::unit(h-compact_y(y),"in"),
                  width=grid::unit(r-l,"in"),height=grid::unit(if(y>2.115)height*.82 else height,"in"),
                  gp=grid::gpar(fill=col,col=NA))
}
feature_bar <- function(key,y,height,col) {
  z <- rows(key)
  rect(xp(z$start-1),xp(z$end),y,height,col)
}
direction <- function(x,y,strand,col,shaft=FALSE) {
  dx <- if(strand=="+") .009 else -.009
  if(shaft) line(x-3*dx,x+dx,y,col=col,lwd=.85)
  grid::grid.lines(grid::unit(x+c(-dx,dx,-dx),"in"),grid::unit(h-compact_y(y)+c(.013,0,-.013),"in"),
                   gp=grid::gpar(col=col,lwd=.85))
}

pdf(file.path(out,"Panel_A.pdf"),width=w,height=h,useDingbats=FALSE,encoding="WinAnsi.enc")
pageCreate(width=w,height=h,default.units="inches",showGuides=FALSE)
params <- pgParams(chrom=chr,chromstart=lo,chromend=hi,assembly="hg38",x=left,width=span,
                   just=c("left","top"),default.units="inches")
dat <- setNames(contacts[c("bin1_start","bin2_start","KR")],c("11_A","11_B","counts"))
gm <- plotHicTriangle(data=dat,params=params,norm="KR",matrix="observed",resolution=res,
                      zrange=c(0,cap),colorTrans="linear",palette=colorRampPalette(c("white",pink)),
                      y=baseline,height=span/2+.025,just=c("left","bottom"))
grid::grid.force()
tips <- list()
for (i in which(anchor_pairs$arrow_drawn)) {
  e <- anchor_pairs$enhancer_bin[i]; p <- anchor_pairs$promoter_bin[i]
  grid::seekViewport("hicTriangle1_inside")
  tip <- grid::deviceLoc(grid::unit(min(e,p)+res/2,"native"),
                         grid::unit(max(e,p)+res/2,"native"),valueOnly=TRUE)
  stopifnot(abs(tip$x-xp((e+p+res)/2))<1e-6,
            abs(tip$y-(h-baseline+span*abs(e-p)/(2*(hi-lo))))<1e-6)
  grid::seekViewport("page")
  delta <- c(-.14,.155)
  gap <- c(-.028,.031)
  grid::grid.segments(grid::unit(tip$x+delta[1],"in"),grid::unit(tip$y+delta[2],"in"),
                      grid::unit(tip$x+gap[1],"in"),grid::unit(tip$y+gap[2],"in"),
                      arrow=grid::arrow(length=grid::unit(.041,"in"),type="closed"),
                      gp=grid::gpar(col="#202020",fill="#202020",lwd=1.08))
  tips[[length(tips)+1L]] <- data.frame(enhancer=anchor_pairs$enhancer[i],enhancer_bin=e,promoter_bin=p,
    tip_x=tip$x,tip_y=h-tip$y,shaft_x=tip$x+delta[1],shaft_y=h-tip$y-delta[2])
}
grid::seekViewport("page")
cols <- rev(colorRampPalette(c("white",pink))(100))
legend_x <- right-.84
for (i in seq_along(cols)) rect(legend_x-.045,legend_x+.045,.49+(i-.5)*.005,.0051,cols[i])
label(as.character(cap),legend_x,.43,8); label("0",legend_x,1.06,8)
annoGenomeLabel(plot=gm,params=params,scale="Kb",fontsize=8.2,y=baseline)
bands <- rbind(LD=c(2.401,2.795),Enhancers=c(2.813,3.224),
               Distance=c(3.242,3.597),Genes=c(3.615,4.25))
grb_center <- mean(c(2.13,bands["LD",1]))
feature_bar("GRB",grb_center,.09,blue)
label("GRB",label_x,grb_center,6.2,rot=90)
for (track in rownames(bands)) {
  y <- mean(bands[track,])
  rect(left,right,y,diff(bands[track,]),"#F5F5F5")
  label(track,label_x,y+if(track=="Enhancers") -.055 else if(track=="Distance") .051 else 0,6.0,rot=90)
}
for (i in seq_len(nrow(gwas))) {
  snp <- gwas$SNP[i]
  ld <- paste(snp,"LD")
  feature_bar(ld,2.625,.075,gray)
  x <- xp(rows(snp)$start)
  line(x,x,2.57,2.69,pink)
  label(snp,x,2.52,7,pink)
  label(gwas$GWAS_genes[i],mean(xp(c(rows(ld)$start,rows(ld)$end))),2.748,6.7,gray)
}
for (i in 1:5) {
  name <- paste0("Enh",i)
  z <- rows(name)
  x <- xp(mean(c(z$start,z$end)))
  text_y <- c(3.018,3.151,3.018,2.894,2.930)[i]
  tick_top <- c(2.976,2.976,2.976,2.873,2.971)[i]
  line(x,x,tick_top,tick_top+.036,pink)
  text_x <- x+c(-.024,-.025,.028,.028,0)[i]
  text_just <- c("right","centre","left","left","centre")[i]
  label(name,text_x,text_y,7,pink,bold=name %in% focal$enhancer_label,just=text_just)
}
for (i in seq_len(nrow(focal))) {
  e <- rows(focal$enhancer_label[i])
  x0 <- xp(focal$target_TSS_hg38[i]); x1 <- xp(e$start)
  y <- c(3.318,3.417,3.516)[i]
  line(x0,x1,y,lwd=.53)
  for (x in c(x0,x1)) line(x,x,y-.016,y+.016,lwd=.53)
  label(paste(round(focal$distance_to_TSS_bp[i]/1000),"kb"),mean(c(x0,x1)),y-.044,7)
}
gene_levels <- c(LGR4=3.79,LIN7C=4.12,"BDNF-AS"=3.79,BDNF=4.12,
                 KIF18A=4.12,METTL15=3.79,LINC02758=3.79)
for (gene in names(gene_levels)) {
  x <- genes[genes$gene==gene,]
  strand <- unique(x$strand)
  stopifnot(nrow(x)>0L,length(strand)==1L)
  y <- gene_levels[gene]
  col <- if(gene=="BDNF") blue else if(gene %in% c("METTL15","LINC02758")) sage else gray
  xl <- xp(min(x$start)-1); xr <- xp(max(x$end))
  line(xl,xr,y,col=col,lwd=.90)
  for (j in seq_len(nrow(x))) rect(xp(x$start[j]-1),xp(x$end[j]),y,.110,col)
  ex <- GRanges(chr,IRanges(x$start,x$end))
  gaps <- setdiff(range(ex),reduce(ex))
  internal <- FALSE
  for (j in seq_along(gaps)) {
    l <- xp(start(gaps)[j]-1); r <- xp(end(gaps)[j])
    if(r-l<.031) next
    internal <- TRUE
    n <- ceiling((r-l)/.16)
    for (mid in l+(seq_len(n)-.5)*(r-l)/n) direction(mid,y,strand,col)
  }
  if(!internal) direction(if(strand=="+") xr+.043 else xl-.043,y,strand,col,shaft=TRUE)
  label(gene,(xl+xr)/2+if(gene=="LGR4") -.025 else if(gene=="BDNF-AS") .046 else 0,y-.134,7,col,bold=gene=="BDNF")
}
dev.off()
if(length(tips)) write.csv(do.call(rbind,tips),file.path(out,"arrow_geometry.csv"),row.names=FALSE)
