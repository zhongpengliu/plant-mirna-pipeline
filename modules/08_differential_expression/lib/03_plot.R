#!/usr/bin/env Rscript
# 03：同一轮检验结果，分别保存 VST 绘图和案例式 RPM 绘图；不重复检验。
# 案例PCA/相关性仍用RPM；新增样本距离先用log10(RPM+1)，避免高丰度绝对差主导。
# 热图/箱线/密度原本已用log10(RPM+1)。所有转换只用于绘图，不改变DESeq2检验。

suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(pheatmap))
group_colors <- function(samples) {
  groups <- unique(as.character(samples$group))
  setNames(grDevices::hcl.colors(length(groups), palette="Dark 3"), groups)
}

plot_pca <- function(x, samples, folder, label) {
  check(nrow(x) >= 2 && any(apply(x, 1, var) > 0), "PCA 缺少可变表达行")
  p <- prcomp(t(x), center=TRUE, scale.=FALSE)
  percent <- 100 * p$sdev^2 / sum(p$sdev^2)
  points <- data.frame(sample=colnames(x), group=samples$group, PC1=p$x[, 1], PC2=p$x[, 2])
  write_tsv(points, file.path(folder, "pca_coordinates.tsv"))
  write_tsv(data.frame(component=paste0("PC", seq_along(percent)), variance_percent=percent),
            file.path(folder, "pca_variance.tsv"))
  figure <- ggplot(points, aes(PC1, PC2, color=group, label=sample)) +
    geom_point(size=3) + ggrepel::geom_text_repel(size=3, seed=8, max.overlaps=Inf,
                                               min.segment.length=0, show.legend=FALSE) +
    scale_color_manual(values=group_colors(samples)) + theme_bw() +
    labs(title=paste("PCA:", label), x=sprintf("PC1 (%.1f%%)", percent[1]), y=sprintf("PC2 (%.1f%%)", percent[2]))
  ggsave(file.path(folder, "pca.pdf"), figure, width=8, height=6)
}

draw_heatmap <- function(x, samples, path, title, cluster_columns, row_labels=FALSE) {
  check(nrow(x) >= 2 && all(is.finite(x)), "热图至少需两行，且数值必须有限")
  annotation <- data.frame(group=factor(samples$group, levels=unique(samples$group)), row.names=samples$sample)
  pheatmap(x, scale="none", cluster_rows=TRUE, cluster_cols=cluster_columns,
           show_rownames=row_labels, annotation_col=annotation,
           annotation_colors=list(group=group_colors(samples)), border_color=NA,
           main=title, filename=path, width=10, height=8)
}

plot_expression <- function(x, heatmap_values, samples, folder, label, cluster_columns) {
  dir.create(folder, recursive=TRUE, showWarnings=FALSE)
  plot_pca(x, samples, folder, label)
  correlation <- cor(x, method="pearson")
  # RPM距离用对数矩阵；VST距离用VST。RPM原表、案例PCA和相关性不改。
  distance_values <- if (label == "case RPM") heatmap_values else x
  sample_distances <- dist(t(distance_values))
  distance <- as.matrix(sample_distances)
  distance_label <- if (label == "case RPM") "log10(RPM+1)" else label
  write_matrix(correlation, file.path(folder, "sample_correlation.tsv"), "sample_id")
  write_matrix(distance, file.path(folder, "sample_distance.tsv"), "sample_id")
  check(all(is.finite(correlation)), "样本相关性不可计算：存在恒定表达列，不能填0代替")
  pheatmap(correlation, cluster_rows=FALSE, cluster_cols=FALSE, display_numbers=TRUE, number_format="%.2f",
           main=paste("Pearson correlation:", label), filename=file.path(folder, "sample_correlation.pdf"), width=8, height=7)
  # 明确传入同一距离对象，避免pheatmap对距离矩阵各行再次算距离来生成树。
  pheatmap(distance, clustering_distance_rows=sample_distances,
           clustering_distance_cols=sample_distances,
           main=paste("Euclidean sample distance:", distance_label),
           filename=file.path(folder, "sample_distance.pdf"), width=8, height=7)
  draw_heatmap(heatmap_values, samples, file.path(folder, "expression_heatmap.pdf"),
               paste("Expression heatmap:", if (label == "case RPM") "log10(RPM+1)" else label), cluster_columns)
  # 案例箱线图/密度图使用 log10(RPM+1)；VST 分支直接使用 VST 值。
  distribution <- data.frame(sample=rep(colnames(x), each=nrow(x)), value=as.vector(heatmap_values))
  distribution$sample <- factor(distribution$sample, levels=samples$sample)
  distribution$group <- rep(samples$group, each=nrow(x))
  axis <- if (label == "case RPM") "log10(RPM+1)" else "VST"
  figure <- ggplot(distribution, aes(sample, value, fill=group)) + geom_boxplot(outlier.shape=NA) +
    scale_fill_manual(values=group_colors(samples)) + theme_bw() + labs(y=axis, x="Sample")
  ggsave(file.path(folder, "expression_boxplot.pdf"), figure, width=10, height=6)
  figure <- ggplot(distribution, aes(value, color=sample)) + geom_density() + theme_bw() +
    labs(x=axis, y="Density")
  ggsave(file.path(folder, "expression_density.pdf"), figure, width=9, height=6)
}

plot_statistics <- function(result, folder, comparison) {
  # NA 不补成显著性；p值为0时仅在画图坐标中截到最小正数，表格原值不变。
  valid <- !is.na(result$padj) & is.finite(result$log2FoldChange)
  points <- result[valid, , drop=FALSE]
  if (!nrow(points)) return(FALSE)
  points$negative_log10_padj <- -log10(pmax(points$padj, .Machine$double.xmin))
  colors <- c(UP="#b65739", DOWN="#246d98", NOT_SIGNIFICANT="#999999")
  figure <- ggplot(points, aes(log2FoldChange, negative_log10_padj, color=direction)) +
    geom_point(size=1.5, alpha=0.8) + scale_color_manual(values=colors) + theme_bw() +
    labs(title=paste(comparison, "(unshrunken LFC)"), x="log2 fold change", y="-log10 adjusted P")
  ggsave(file.path(folder, "volcano.pdf"), figure, width=8, height=6)
  figure <- ggplot(points, aes(log10(baseMean+1), log2FoldChange, color=direction)) +
    geom_point(size=1.5, alpha=0.8) + scale_color_manual(values=colors) + theme_bw() +
    labs(title=paste("MA:", comparison), x="log10(mean DESeq2-normalized count + 1)", y="log2 fold change")
  ggsave(file.path(folder, "MA.pdf"), figure, width=8, height=6)
  TRUE
}

main <- function(root) {
  samples <- read.delim(file.path(root, "inputs/samples.tsv"), colClasses="character")
  comparisons <- read.delim(file.path(root, "inputs/comparisons.tsv"), colClasses="character")
  vst <- read_matrix(file.path(root, "plots_vst/vst_matrix.tsv"))
  rpm_all <- read_matrix(file.path(root, "inputs/rpm.tsv"))
  check(all(rownames(vst) %in% rownames(rpm_all)) && identical(colnames(vst), samples$sample), "绘图输入不对应")
  rpm <- rpm_all[rownames(vst), colnames(vst), drop=FALSE]
  case_folder <- file.path(root, "plots_case_rpm")
  dir.create(case_folder, recursive=TRUE, showWarnings=FALSE)
  write_matrix(rpm, file.path(case_folder, "rpm_matrix.tsv"))
  log_rpm <- log10(rpm+1)
  write_matrix(log_rpm, file.path(case_folder, "log10_rpm_plus1.tsv"))
  plot_expression(vst, vst, samples, file.path(root, "plots_vst"), "VST", TRUE)
  plot_expression(rpm, log_rpm, samples, case_folder, "case RPM", FALSE)
  notes <- c("两种绘图使用同一组通过预过滤的行；PCA使用全部行，中心化、不标准化。",
             "VST: blind=FALSE；RPM分母先于预过滤计算，详见 inputs/rpm_denominators.tsv。",
             "案例式PCA/相关性直接用RPM；热图log10(RPM+1)，行聚类、列不聚类；没有行Z-score。",
             "新增RPM样本距离使用log10(RPM+1)，不是原RPM距离；VST样本距离使用VST。",
             "两种距离图的树都直接使用各自的样本距离对象；连接方式complete，不对距离矩阵再次计算距离。",
             "差异检验只有一套，不因VST/RPM而重复；使用配置中的独立生物重复，没有自动删除样本。")
  for (comparison in comparisons$comparison) {
    folder <- file.path(root, "differential", comparison)
    result <- read.delim(file.path(folder, "all.tsv"), check.names=FALSE)
    if (!plot_statistics(result, folder, comparison)) notes <- c(notes, paste(comparison, "无可绘制padj；未创建MA/火山图"))
    selected <- head(result$feature_id[result$direction %in% c("UP", "DOWN")], 40)
    for (variant in c("plots_vst", "plots_case_rpm")) {
      folder <- file.path(root, variant)
      writeLines(selected, file.path(folder, paste0(comparison, "_heatmap_features.txt")))
      if (length(selected) < 2) {
        notes <- c(notes, paste(comparison, variant, "显著行不足2，未创建差异热图"))
        next
      }
      x <- if (variant == "plots_vst") vst else log_rpm
      draw_heatmap(x[selected, , drop=FALSE], samples, file.path(folder, paste0(comparison, "_heatmap.pdf")),
                   paste(comparison, if (variant == "plots_vst") "VST" else "log10(RPM+1)"),
                   variant == "plots_vst", TRUE)
    }
  }
  writeLines(notes, file.path(root, "PLOT_NOTES.txt"))
  cat("03 完成：VST和案例式RPM图分别保存：", root, "\n")
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) != 1) stop("用法：Rscript 03_plot.R 本路线/results绝对路径")
  here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))))
  source(file.path(here, "_common.R"))
  main(normalizePath(args[1], mustWork=TRUE))
}
