#!/usr/bin/env Rscript
# 02：一条计数路线拟合一次 DESeq2，提取配置中的比较；VST 只供绘图。
# 输入：本路线 results/inputs/；输出：differential/、plots_vst/vst_matrix.tsv。

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1) stop("用法：Rscript 02_deseq2.R 本路线/results绝对路径")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))))
source(file.path(here, "_common.R"))
suppressPackageStartupMessages(library(DESeq2))
# 改进 H3：LFC 收缩使用 apeglm（Zhu et al. 2018）；环境 mirna-rstats 已含 bioconductor-apeglm。
check(requireNamespace("apeglm", quietly=TRUE), "缺少 apeglm；请在 mirna-rstats 环境安装 bioconductor-apeglm")

# 两条路线完全相同的预先设定；不是根据显著结果数量再调参数。
# 改进 H3：预过滤收紧为“至少 MIN_SAMPLES 个样本 count >= MIN_COUNT”，
# MIN_SAMPLES 取 max(2, 最小组规模)，避免只在单个样本出现的噪声行进入模型。
MIN_COUNT <- 5L
LFC_SHRINK <- "apeglm"
ALPHA <- 0.05              # 每个比较内 BH 校正；padj <0.05。
MIN_ABS_LFC <- 1           # |log2FoldChange| >=1，同时保留上调/下调。

root <- normalizePath(args[1], mustWork=TRUE)
out <- file.path(root, "differential")
check(!dir.exists(out), paste("已有 02 输出，不覆盖：", out))
raw_counts <- read_matrix(file.path(root, "inputs/counts.tsv"))
samples <- read.delim(file.path(root, "inputs/samples.tsv"), check.names=FALSE, colClasses="character")
comparisons <- read.delim(file.path(root, "inputs/comparisons.tsv"), check.names=FALSE, colClasses="character")
features <- read.delim(file.path(root, "inputs/features.tsv"), check.names=FALSE, colClasses="character")
check(identical(colnames(raw_counts), samples$sample) && !anyDuplicated(samples$sample), "样本顺序/名称不一致")
check(all(is.finite(raw_counts)) && all(raw_counts >= 0) && all(raw_counts == floor(raw_counts)), "输入不是原始非负整数计数")
check(identical(rownames(raw_counts), features$feature_id), "计数与注释顺序不一致")
groups <- unique(samples$group)
MIN_SAMPLES <- max(2L, min(table(samples$group)))
keep <- rowSums(raw_counts >= MIN_COUNT) >= MIN_SAMPLES
check(sum(keep) >= 2 && all(colSums(raw_counts[keep, , drop=FALSE]) > 0), "过滤后表达行过少或有零计数样本")
storage.mode(raw_counts) <- "integer"
samples$group <- factor(samples$group, levels=groups)
check(!anyNA(samples$group) && !anyDuplicated(samples[c("group", "replicate")]), "组内生物重复标记重复/分组缺失")
check(nrow(comparisons) > 0 && !anyDuplicated(comparisons$comparison) &&
      all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", comparisons$comparison)), "比较名称为空、重复或非法")
for (i in seq_len(nrow(comparisons))) {
  pair <- unlist(comparisons[i, c("numerator", "denominator")], use.names=FALSE)
  check(length(unique(pair)) == 2 && all(pair %in% groups) &&
        all(table(samples$group)[pair] >= 2), "比较中的每组至少需要两个独立生物重复")
}
rownames(samples) <- samples$sample
dds <- DESeqDataSetFromMatrix(raw_counts[keep, , drop=FALSE], samples, design=~group)
# 若每行都含零，默认几何均值不能估计 size factor；仅此时采用官方 poscounts。
sf_type <- if (any(rowSums(raw_counts[keep, , drop=FALSE] > 0) == ncol(raw_counts))) "ratio" else "poscounts"
dds <- estimateSizeFactors(dds, type=sf_type)
dds <- DESeq(dds)
# 不使用默认抽取1000行的 vst()；成熟 miRNA 行数可能不足1000。
# 先完成数值计算，再写结果，避免 VST 计算失败后留下看似完整的差异目录。
vsd <- varianceStabilizingTransformation(dds, blind=FALSE)

dir.create(out, recursive=TRUE)
write_tsv(data.frame(feature_id=rownames(raw_counts), total_count=rowSums(raw_counts),
                     samples_ge_min_count=rowSums(raw_counts >= MIN_COUNT), retained=keep),
          file.path(out, "feature_filter.tsv"))
normalized <- counts(dds, normalized=TRUE)
write_matrix(normalized, file.path(out, "deseq2_normalized_counts.tsv"))
write_tsv(data.frame(sample=colnames(dds), size_factor=sizeFactors(dds)), file.path(out, "size_factors.tsv"))
saveRDS(dds, file.path(out, "model.rds"))
annotation <- features[match(rownames(dds), features$feature_id), , drop=FALSE]
summary <- list()
for (i in seq_len(nrow(comparisons))) {
  pair <- unlist(comparisons[i, c("numerator", "denominator")], use.names=FALSE)
  comparison <- comparisons$comparison[i]
  folder <- file.path(out, comparison)
  dir.create(folder)
  # 正值表示 numerator 高于 denominator；名称不决定比较方向。
  res_raw <- results(dds, contrast=c("group", pair), alpha=ALPHA)
  # apeglm 只接受 coef；以 denominator 为参照重新拟合一个同设计模型取系数，
  # 使收缩后的方向与未收缩 contrast 一致（正值 = numerator 高）。
  dds_ref <- dds
  dds_ref$group <- relevel(dds_ref$group, ref=pair[2])
  dds_ref <- nbinomWaldTest(dds_ref)
  coef_name <- paste0("group_", make.names(pair[1]), "_vs_", make.names(pair[2]))
  check(coef_name %in% resultsNames(dds_ref), paste("找不到 apeglm 系数：", coef_name))
  shrunk <- lfcShrink(dds_ref, coef=coef_name, type=LFC_SHRINK, res=results(dds_ref, name=coef_name, alpha=ALPHA), quiet=TRUE)
  res <- as.data.frame(res_raw)
  res$log2FoldChange_unshrunken <- res$log2FoldChange
  res$lfcSE_unshrunken <- res$lfcSE
  res$log2FoldChange <- shrunk$log2FoldChange[match(rownames(res), rownames(shrunk))]
  res$lfcSE <- shrunk$lfcSE[match(rownames(res), rownames(shrunk))]
  # padj/pvalue 仍来自 Wald 检验；显著性阈值作用于收缩后的 LFC。
  significant <- !is.na(res$padj) & is.finite(res$log2FoldChange) & res$padj < ALPHA & abs(res$log2FoldChange) >= MIN_ABS_LFC
  direction <- ifelse(significant, ifelse(res$log2FoldChange > 0, "UP", "DOWN"), "NOT_SIGNIFICANT")
  direction[is.na(res$padj)] <- "NOT_EVALUATED"
  averages <- sapply(groups, function(g) rowMeans(normalized[, samples$group == g, drop=FALSE]))
  colnames(averages) <- paste0("mean_", groups)
  result <- data.frame(annotation, res, averages, direction=direction, check.names=FALSE)
  result <- result[order(result$padj, result$pvalue, na.last=TRUE), , drop=FALSE]
  write_tsv(result, file.path(folder, "all.tsv"))
  # 补充表：未收缩 LFC 的原始 Wald 结果，便于与旧版本对照。
  write_tsv(data.frame(annotation, as.data.frame(res_raw), check.names=FALSE), file.path(folder, "all_unshrunken.tsv"))
  write_tsv(result[result$direction %in% c("UP", "DOWN"), ], file.path(folder, "significant.tsv"))
  write_tsv(result[result$direction == "UP", ], file.path(folder, "up.tsv"))
  write_tsv(result[result$direction == "DOWN", ], file.path(folder, "down.tsv"))
  summary[[comparison]] <- data.frame(comparison=comparison, retained=nrow(res),
      padj_NA=sum(is.na(res$padj)), up=sum(direction == "UP"), down=sum(direction == "DOWN"))
}
write_tsv(do.call(rbind, summary), file.path(out, "summary.tsv"))
write_tsv(data.frame(parameter=c("design", "prefilter_min_count", "prefilter_min_samples", "alpha", "min_abs_log2FoldChange_shrunken",
                              "size_factor_method", "VST_blind", "LFC_shrinkage"),
                     value=c("~group", MIN_COUNT, MIN_SAMPLES, ALPHA, MIN_ABS_LFC, sf_type, "FALSE", LFC_SHRINK)),
          file.path(out, "settings.tsv"))
capture.output(sessionInfo(), file=file.path(out, "sessionInfo.txt"))

# VST 与检验使用相同的保留行；这里只导出绘图矩阵。
vst_dir <- file.path(root, "plots_vst")
dir.create(vst_dir, showWarnings=FALSE)
write_matrix(assay(vsd), file.path(vst_dir, "vst_matrix.tsv"))
cat("02 完成：", sum(keep), "行拟合一次 ~group；", nrow(comparisons), "个配置比较：", out, "\n")
