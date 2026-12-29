# 08e 只画描述性图。图中蓝色为下降，朱红为上升。比较方向见 08a/contrasts.tsv。
suppressPackageStartupMessages(library(ggplot2))
palette_de <- c(UP="#BF4823",DOWN="#086D91",FDR_ONLY="#8B6BB4",NS="#ACBBC2",UNTESTED="#5B6269")
heat <- colorRampPalette(c("#155D86","#F7F6F2","#BE4D2B"))(90)
base <- theme_minimal(base_size=12) +
  theme(panel.grid.minor=element_blank(),legend.position="bottom",
        plot.title=element_text(face="bold"),strip.text=element_text(face="bold"),
        plot.title.position="plot",plot.margin=margin(15,18,12,15))
save_plot <- function(p,name,width=9,height=5.8) {
  png(file.path("08e",paste0(name,".png")),width=width,height=height,
      units="in",res=155,type="cairo",bg="white")
  print(p+base)
  dev.off()
}
plot_qc <- function() {
  p <- read_tab("08b/pca.tsv",TRUE)
  p[3:6] <- lapply(p[3:6],as.numeric)
  # 轻移相邻样本的文字，用引线指向原始点，保留真实坐标。
  xspan <- max(diff(range(p$PC1)),.001)
  yspan <- max(diff(range(p$PC2)),.001)
  p$label_y <- p$PC2
  used <- integer()
  for (i in order(p$PC2)) {
    close <- used[abs(p$PC1[used]-p$PC1[i])<.17*xspan]
    while (any(abs(p$label_y[i]-p$label_y[close])<.085*yspan))
      p$label_y[i] <- p$label_y[i]+.09*yspan
    used <- c(used,i)
  }
  p$label_x <- p$PC1+.048*xspan
  g <- ggplot(p,aes(PC1,PC2,colour=factor(group))) +
    geom_segment(aes(xend=label_x,yend=label_y),linewidth=.35,colour="#81949A")+
    geom_point(size=3.7)+geom_text(aes(x=label_x,y=label_y,label=sample),hjust=0,size=3.5,show.legend=FALSE)+
    scale_x_continuous(expand=expansion(mult=c(.06,.17)))+
    scale_colour_manual(values=grDevices::hcl.colors(length(unique(p$group)),"Dark 3"))+
    labs(title="S1 | Sample profiles",subtitle="Variance-stabilized counts, centered by sequence",
         x=sprintf("PC1  %.1f%%",p$PC1_pct[1]),y=sprintf("PC2  %.1f%%",p$PC2_pct[1]),colour="Group")
  save_plot(g,"pca")
  v <- read_tab("08b/vst_S1.tsv",ids="sequence_id")
  cm <- cor(as.matrix(v[-1]))
  pheatmap::pheatmap(cm,cluster_rows=FALSE,cluster_cols=FALSE,
      color=colorRampPalette(c("#FAF8F1","#A8D8D5","#59A0B4"))(100),
      display_numbers=ncol(cm)<=15,number_format="%.3f",number_color="#191D22",
      main="S1 | Pearson correlation (VST)",border_color="white",
      filename="08e/correlation.png",width=max(8,ncol(cm)*.65),height=max(7,ncol(cm)*.6))
}
plot_tests <- function(y,g) {
  k <- length(unique(y$comparison))
  ncol_panel <- min(3L,k)
  h <- 1.8+3.8*ceiling(k/ncol_panel)
  w <- 2+3.6*ncol_panel
  y$score <- -log10(pmax(y$padj,.Machine$double.xmin))
  y$call <- factor(y$call,levels=names(palette_de))
  volcano <- ggplot(y,aes(shrunk_log2FC,score,colour=call))+
    geom_vline(xintercept=c(-1,1),linetype=2,colour="#9EACB2")+
    geom_hline(yintercept=-log10(.05),linetype=2,colour="#9EACB2")+
    geom_point(size=2.1,alpha=.84,na.rm=TRUE)+scale_colour_manual(values=palette_de,na.translate=FALSE)+
    facet_wrap(~comparison,ncol=ncol_panel)+
    labs(title=paste(g,"| Volcano"),subtitle="BH within each contrast and grade. Untestable rows omitted.",
         x="Shrunken log2 fold change",y="-log10 adjusted P",colour=NULL)
  save_plot(volcano,paste0(g,"_volcano"),w,h)
  ma <- ggplot(y,aes(baseMean,shrunk_log2FC,colour=call))+
    geom_hline(yintercept=c(-1,1),linetype=2,colour="#9EACB2")+
    geom_hline(yintercept=0,colour="#9EACB2")+
    geom_point(size=2.1,alpha=.84)+scale_x_log10()+scale_colour_manual(values=palette_de)+
    facet_wrap(~comparison,ncol=ncol_panel)+
    labs(title=paste(g,"| MA"),subtitle="Effects of untestable rows are descriptive only.",
         x="Mean normalized count (log scale)",y="Shrunken log2 fold change",colour=NULL)
  save_plot(ma,paste0(g,"_ma"),w,h)
  mat <- read_tab("08b/normalized_counts.tsv",ids="sequence_id")
  ids <- unique(y$sequence_id[y$priority])
  if (length(ids)<1) return(invisible(NULL))
  z <- log2(as.matrix(mat[match(ids,mat$sequence_id),-1,drop=FALSE])+1)
  rownames(z) <- ids
  pheatmap::pheatmap(z,scale="row",cluster_cols=FALSE,cluster_rows=nrow(z)>1,
    color=heat,border_color="white",fontsize_row=9,
    main=paste(g,"| Priority sequences  /  row z-score of log2(normalized + 1)"),
    filename=paste0("08e/",g,"_priority.png"),height=max(6,2+nrow(z)*.22),width=9)
}
plot_influence <- function(x) {
  z <- x[!startsWith(x$scenario,"exclude_group_"),]
  q <- ggplot(z,aes(delta_log2FC,scenario,fill=grade))+
    geom_vline(xintercept=0,colour="#A8BBC0")+
    geom_boxplot(width=.55,outlier.size=1,alpha=.85)+
    facet_wrap(~comparison,ncol=1)+scale_fill_manual(values=c(S1="#127980",S2="#DEA05D"))+
    labs(title="Sensitivity | Effect shifts",subtitle="All retained sequences, including Cook flags",
         x="Unshrunken log2 fold change minus full model estimate",y=NULL,fill="Grade")
  save_plot(q,"influence",10,2.1+length(unique(z$comparison))*(.8+.45*length(unique(z$scenario))))
}
