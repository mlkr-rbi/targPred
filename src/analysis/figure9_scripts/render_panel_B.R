# Fig. 9 Panel B (POU3F2 and the schizophrenia loci).
# Inputs from data/analysis/figure9/inputs (see prepare_pou3f2_inputs.R). Run before render_panel_A.R.
# Usage: cd <project_dir> && Rscript src/analysis/figure9_scripts/render_panel_B.R --combined-build data/analysis/figure9/outputs
# Render Panel B from frozen TPM and saved empirical P-values.
inputs <- "data/analysis/figure9/inputs"
e <- read.csv(file.path(inputs,"enhancer_labels.csv"))$hg19
roster <- read.csv(file.path(inputs,"roster.csv"))
genes <- roster$gene
tx <- roster$transcript_id
data_file <- function(name) file.path(inputs,name)

checksums <- strsplit(readLines(data_file("input_checksums.sha256")), "  ", fixed=TRUE)
stopifnot(length(checksums)==2L)
for (entry in checksums) {
    path <- file.path(inputs,entry[2])
    stopifnot(digest::digest(file=path,algo="sha256")==entry[1])
}
r <- read.csv(data_file("EP_family_results.csv"))
x <- readRDS(data_file("EP_family_TPM.rds"))
pid <- unique(r$pid)[match(tx,sub("^.*:","",unique(r$pid)))]
stopifnot(nrow(roster)==7L,nrow(r)==21L, all(r$verified_n==21L), all(r$candidate_id=="TP500-04355"),
          all(table(r$enhancer,r$pid)==1L), setequal(r$enhancer,e),
          setequal(pid,rownames(x$promoter)), identical(colnames(x$activity),colnames(x$promoter)),
          ncol(x$activity)==309L, !anyDuplicated(colnames(x$activity)),
          all(is.finite(x$activity)),all(x$activity>=0),all(is.finite(x$promoter)),all(x$promoter>=0),
          identical(unname(rowSums(x$activity[e,]>0)),c(35,16,44)),
          all(abs(r$verified_adjusted-pmin(1,r$raw*21))<1e-14),
          all(is.finite(r$verified_adjusted)),all(r$verified_adjusted>=0 & r$verified_adjusted<=1))

args <- commandArgs(TRUE)
combined <- "--combined-build" %in% args
if (combined) {
    out <- normalizePath(args[match("--combined-build",args)+1],mustWork=TRUE)
} else stop("Use --combined-build BUILD_DIRECTORY")

stem <- if(combined) "Panel_B_layout" else "POU3F2_panel_B"
pdf_path <- file.path(out,paste0(stem,".pdf"))
png_path <- file.path(out,paste0(stem,".png"))
width <- if(combined) 482/72 else 175/25.4
offset <- if(combined) .50 else 0
# Select columns only for display, after verifying all 21 saved comparisons.
shown <- seq_along(pid)
stopifnot(!anyNA(shown), !anyDuplicated(shown))
left <- 0.91
cell <- (width-left-0.13)/length(shown)
tops <- if(combined) 6.25+(0:2)*.78 else c(0.56,1.73)
cell_height <- .71
height <- max(tops)+cell_height+.08
cairo_pdf(pdf_path,width=width,height=height,family="sans",pointsize=8)
par(mar=rep(0,4))
plot.new()
pink <- RColorBrewer::brewer.pal(8,"PiYG")[1]
gray <- "#666666"
labels <- roster$display_label
expr <- log10(x$promoter+1)
ceiling_tpm <- ceiling(max(expr)*2)/2
# Leave room for the significance symbol above the observed expression range.
ylim <- c(0,ceiling_tpm+0.27)
marks <- list()
for (i in seq_along(tops)) for (column in seq_along(shown)) {
    j <- shown[column]
    rec <- r[r$enhancer==e[i] & r$pid==pid[j],]
    stopifnot(nrow(rec)==1L, rec$gene==genes[j])
    on <- x$activity[e[i],]>0
    v <- expr[pid[j],]
    x0 <- left+(column-1)*cell
    top <- tops[i]
    par(fig=c(x0/width,(x0+cell-0.055)/width,1-(top+cell_height)/height,1-top/height),
        mar=rep(0,4),new=TRUE,xaxs="r",yaxs="i")
    bean <- beanplot::beanplot(v[!on],v[on],show.names=FALSE,
        bw="nrd0",log="",side="both",overallline="median",beanlines="median",
        col=list(gray,c(pink,"white")),what=c(0,1,1,0),border=NA,
        ylim=ylim,axes=FALSE,frame.plot=FALSE,beanlinewd=1.3)
    stopifnot(isTRUE(all.equal(as.numeric(unlist(bean$stats)),c(median(v[!on]),median(v[on])))))
    adjusted <- rec$verified_adjusted
    significant <- adjusted < 0.05 && genes[j]=="POU3F2"
    focal <- significant && i==1
    border <- if (significant) pink else "#858585"
    box(col=border,lwd=if (focal) 1.65 else if (significant) 1.05 else .55)
    if (column==1) axis(2,at=seq(0,ceiling_tpm,0.5),las=1,cex.axis=0.85,
                   mgp=c(0,0.15,0),tck=-0.04,lwd=0,lwd.ticks=0.55,col.ticks="#666666")
    marker <- if (adjusted<=0.001) "***" else if (adjusted<=0.01) "**" else if (adjusted<=0.05) "*" else ""
    if (nzchar(marker)) text(par("usr")[2]-0.08*diff(par("usr")[1:2]),ylim[2]-0.47,
                             marker,adj=c(1,0.5),font=2,cex=1.45,col="black")
    marks[[length(marks)+1L]] <- data.frame(row=i,column=column,promoter_id=pid[j],adjusted,
                                          marker,x0,x1=x0+cell-0.055,top,bottom=top+cell_height)
}
text_at <- function(label,x,y,size,face="plain",color="black",rot=0) {
    grid::grid.text(label,grid::unit(x,"in"),grid::unit(height-y,"in"),rot=rot,
                    gp=grid::gpar(fontsize=size,fontface=face,col=color,fontfamily=if(label %in% c("A","B")) "Nimbus Sans Narrow" else "sans"))
}
if (combined) {
    text_at("A",.16,.18,23,"plain")
    text_at("B",.16,5.98,23,"plain")
}
if(!combined) text_at("B",0.18,0.22,12,"bold")
for (column in seq_along(shown)) {
    j <- shown[column]
    center <- left+(column-.5)*cell-.0275
    text_at(labels[j],center,if(combined) 6.02 else .40,9.6,"bold")

}
for (i in seq_along(tops)) {
    on <- x$activity[e[i],]>0
    text_at(paste(if(combined) "Enh" else "Enhancer",i,sep=if(combined) "" else " "),0.468,tops[i]+0.37,7.4,"bold")
    text_at(paste("E0:",sum(!on)),0.468,tops[i]+0.54,6.6,color=gray)
    text_at(paste("E+:",sum(on)),0.468,tops[i]+0.69,6.6,color=pink)
}
dev.off()
write.csv(do.call(rbind,marks),file.path(out,"expected_markers.csv"),row.names=FALSE)
quit()
