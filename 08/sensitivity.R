# 08d 默认比较 Clean 总量与主标准化。给出待核查组名，按组内每个样本分别留出。
# 复用原候选、原始计数和本层 BH 总数。留出时沿用 08b 对应样本的因子。
source("tables.R")
source("model.R")
d <- analysis_inputs()
s <- d$samples
f <- get_factors(s)
main <- read_tab("08c/all.tsv")
groups <- unique(commandArgs(trailingOnly=TRUE))
if (!all(groups %in% s$group) || any(table(s$group)[groups]<3))
  stop("留出组必须存在且至少有 3 个独立文库")
new_folder("08d")
key <- function(z) paste(z$comparison,z$sequence_id,sep="\t")
stopifnot(!anyDuplicated(key(main)))

refit <- function(scenario,keep,sf,comparisons) {
  cat("Running",scenario,"on",sum(keep),"libraries\n")
  out <- list()
  for (grade in unique(d$meta$sequence_grade)) {
    x <- d$counts[d$meta$sequence_grade==grade,keep,drop=FALSE]
    sample_set <- s[keep,,drop=FALSE]
    fit <- fit_layer(x,sample_set,sf[keep])
    y <- test_pairs(fit,sample_set,comparisons,grade)
    ref <- main[match(key(y),key(main)),]
    stopifnot(identical(ref$sequence_id,y$sequence_id), all(ref$n_bh==y$n_bh))
    y$scenario <- scenario
    y$fit_type <- attr(dispersionFunction(fit),"fitType")
    y$main_call <- ref$call
    y$main_status <- ref$status
    y$main_log2FC <- ref$log2FC
    y$main_SE <- ref$SE
    y$main_padj <- ref$padj
    y$main_shrunk <- ref$shrunk_log2FC
    y$delta_log2FC <- y$log2FC-ref$log2FC
    y$sign_flip <- y$log2FC*ref$log2FC<0
    y$kept_direction <- ref$priority & ref$call==y$call
    y$lost_priority <- ref$priority & !y$priority
    y$gained_priority <- !ref$priority & y$priority
    out[[grade]] <- y
  }
  do.call(rbind,out)
}
runs <- list(refit("clean_depth",rep(TRUE,nrow(s)), f$clean_factor, d$pairs))
for (g in groups) {
  for (sample in s$sample[s$group==g]) {
    runs[[length(runs)+1]] <- refit(paste0("drop_",sample),s$sample!=sample,
                                   f$size_factor,d$pairs)
  }
  # 单独检查不含该组的对比。移除整组后重新估计离散度，结果只供诊断。
  other <- subset(d$pairs,numerator!=g & denominator!=g)
  if (nrow(other)>0) runs[[length(runs)+1]] <- refit(paste0("exclude_group_",g),
                                         s$group!=g,f$size_factor,other)
}
res <- do.call(rbind,runs)
write_tab(res,"08d/all.tsv")
blocks <- split(res,list(res$scenario,res$grade,res$comparison),drop=TRUE)
summary <- do.call(rbind,lapply(blocks,function(z) {
  data.frame(scenario=z$scenario[1],fit_type=z$fit_type[1],summary_rows(z),
    kept_direction=sum(z$kept_direction),lost=sum(z$lost_priority),gained=sum(z$gained_priority),
    new_from_untested=sum(z$gained_priority & z$main_call=="UNTESTED"),
    reversed_priority=sum(z$priority & z$main_call %in% c("UP","DOWN") & !z$kept_direction),
    median_abs_delta=median(abs(z$delta_log2FC),na.rm=TRUE))
}))
write_tab(summary,"08d/summary.tsv")
print(summary,row.names=FALSE)
