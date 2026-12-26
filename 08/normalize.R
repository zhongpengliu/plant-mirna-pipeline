# 08b 只用过滤后的 S1 估计一套因子。查看 size_factors.tsv、PCA 及相关性。
source("tables.R")
suppressPackageStartupMessages(library(DESeq2))
d <- analysis_inputs()
s <- d$samples
x <- d$counts[d$meta$sequence_grade=="S1",,drop=FALSE]
stopifnot(all(colSums(x)>0))
positive <- rowSums(x>0)==ncol(x)
method <- if (any(positive)) "ratio" else "poscounts"
design_table <- data.frame(group=factor(s$group),row.names=s$sample)
# 仅在模型内改名，避免 A-B 和 A.B 被 R 转成同名系数。保留原分组和水平顺序。
levels(design_table$group) <- paste0("G", seq_len(nlevels(design_table$group)))
dds <- DESeqDataSetFromMatrix(x, design_table, ~group)
dds <- estimateSizeFactors(dds,type=method)
sf <- sizeFactors(dds)
stopifnot(all(is.finite(sf) & sf>0))

# 标准化诊断。去掉单条参照后，比较相对因子改变多少，正式因子保持不变。
center <- function(z) z/exp(mean(log(z)))
ref <- if (method=="ratio") x[positive,,drop=FALSE] else x
if (nrow(ref)<2) stop("仅有一条序列参与因子估计，不能可靠确定相对尺度")
influence <- vapply(seq_len(nrow(ref)), function(i) {
  rest <- ref[-i,,drop=FALSE]
  if (any(colSums(rest)==0)) return(rep(NA_real_,ncol(rest)))
  alt <- estimateSizeFactorsForMatrix(rest,type=method)
  100*(center(alt)/center(sf)-1)
},numeric(ncol(x)))
dimnames(influence) <- list(s$sample,rownames(ref))
factors <- data.frame(s,method=method,n_reference=colSums(ref>0),
                      size_factor=sf, clean_factor=center(s$clean),
                      max_drop_one_pct=apply(abs(influence),1,max))

# VST 仅用于样本诊断和绘图。候选可能少于 1000 条，使用全量转换函数。
dds <- estimateDispersions(dds,quiet=TRUE)
v <- assay(varianceStabilizingTransformation(dds,blind=FALSE))
if (any(!is.finite(v)) || any(apply(v,2,sd)==0)) stop("VST 无有效变异")
pc <- prcomp(t(v),center=TRUE,scale.=FALSE)
pct <- 100*pc$sdev^2/sum(pc$sdev^2)
new_folder("08b")
write_tab(factors, "08b/size_factors.tsv")
write_matrix(t(influence),"08b/reference_drop_pct.tsv")
write_matrix(sweep(d$counts,2,sf,"/"),"08b/normalized_counts.tsv")
write_matrix(v,"08b/vst_S1.tsv")
write_tab(data.frame(s[c("sample","group")],pc$x[,1:2],PC1_pct=pct[1],PC2_pct=pct[2]),
          "08b/pca.tsv")
write_tab(data.frame(sample=s$sample,cor(v),check.names=FALSE),"08b/correlation.tsv")
print(factors)
cat("VST PCA variance (%)", pct[1:2], "\n")
