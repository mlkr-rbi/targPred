# Fig. 8 Panel B: beanplots of promoter expression in samples where each of Enh1-5 is inactive (grey) or active (pink), with Bonferroni markers.
# Usage: cd <project_dir> && Rscript src/analysis/figure8_scripts/render_panel_B.R data/analysis/figure8/outputs
# Layout and beanplot conventions adapted from the finalized POU3F2 figure.
inputs <- "data/analysis/figure8/inputs"
out <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE)
x <- readRDS(file.path(inputs,"plot_TPM.rds"))
ep <- read.csv(file.path(inputs,"EP_family_validation.csv"))
stopifnot(nrow(ep)==96L,all(ep$bonferroni_n==96L),length(x$enhancers)==5L,
          length(x$promoter_id)==6L,ncol(x$activity)==309L,
          identical(colnames(x$activity),colnames(x$promoter)))
width <- 482/72
left <- .91
cell <- (width-left-.13)/length(x$promoter_id)
tops <- 6.25 + (0:4)*.66
cell_height <- .59
height <- max(tops)+cell_height+.11
pink <- RColorBrewer::brewer.pal(8,"PiYG")[1]
gray <- "#666666"
expr <- log10(x$promoter+1)
ceiling <- ceiling(max(expr)*2)/2
ylim <- c(0,ceiling+.27)
cairo_pdf(file.path(out,"Panel_B_layout.pdf"),width=width,height=height,family="sans",pointsize=8)
par(mar=rep(0,4))
plot.new()
marks <- list()
for (i in seq_along(tops)) for (j in seq_along(x$promoter_id)) {
    e <- x$enhancers[i]; pid <- x$promoter_id[j]
    rec <- ep[ep$enhancer_hg19==e & ep$promoter_id==pid,]
    stopifnot(nrow(rec)==1L,rec$enhancer_label==paste0("Enh",i),nzchar(rec$LD_support))
    on <- x$activity[e,]>0
    v <- expr[pid,]
    x0 <- left+(j-1)*cell
    x1 <- x0+cell-.055
    top <- tops[i]
    par(fig=c(x0/width,x1/width,1-(top+cell_height)/height,1-top/height),
        mar=rep(0,4),new=TRUE,xaxs="r",yaxs="i")
    bean <- beanplot::beanplot(v[!on],v[on],show.names=FALSE,
        bw="nrd0",log="",side="both",overallline="median",beanlines="median",
        col=list(gray,c(pink,"white")),what=c(0,1,1,0),border=NA,
        ylim=ylim,axes=FALSE,frame.plot=FALSE,beanlinewd=1.3)
    stopifnot(isTRUE(all.equal(as.numeric(unlist(bean$stats)),c(median(v[!on]),median(v[on])))))
    adjusted <- rec$adjusted_empP
    highlight <- adjusted<=.05 && j %in% c(1L,2L)
    box(col=if(highlight) pink else "#858585",lwd=if(highlight) 1.05 else .55)
    if (j==1L) axis(2,at=seq(0,ceiling,.5),las=1,cex.axis=.85,
                   mgp=c(0,.15,0),tck=-.04,lwd=0,lwd.ticks=.55,col.ticks=gray)
    marker <- if (adjusted<=.001) "***" else if (adjusted<=.01) "**" else if (adjusted<=.05) "*" else ""
    if (nzchar(marker)) text(par("usr")[2]-.08*diff(par("usr")[1:2]),ylim[2]-.47,
                             marker,adj=c(1,.5),font=2,cex=1.45,col="black")
    marks[[length(marks)+1L]] <- data.frame(row=i,column=j,enhancer=e,promoter_id=pid,
        adjusted,marker,x0,x1,top,bottom=top+cell_height,E0=sum(!on),Eplus=sum(on))
}
text_at <- function(label,x,y,size,face="plain",color="black") {
    grid::grid.text(label,grid::unit(x,"in"),grid::unit(height-y,"in"),
                    gp=grid::gpar(fontsize=size,fontface=face,col=color,fontfamily=if(label %in% c("A","B")) "Nimbus Sans Narrow" else "sans"))
}
text_at("A",.16,.18,23,"plain")
text_at("B",.16,5.98,23,"plain")
for (j in seq_along(x$promoter_id)) {
    center <- left+(j-.5)*cell-.0275
    text_at(x$promoter_label[j],center,6.02,9.6,"bold")

}
for (i in seq_along(tops)) {
    on <- x$activity[x$enhancers[i],]>0
    text_at(paste0("Enh",i),.468,tops[i]+.16,8.7,"bold")
    text_at(paste("E0:",sum(!on)),.468,tops[i]+.32,7.9,color=gray)
    text_at(paste("E+:",sum(on)),.468,tops[i]+.48,7.9,color=pink)
}
dev.off()
write.csv(do.call(rbind,marks),file.path(out,"expected_markers.csv"),row.names=FALSE)
