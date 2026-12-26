# 08f 共用函数。只改变 size factors 的估计，所有入选的 S1 和 S2 均保留。
# 参数 x 仅含 S1 原始计数。ratio 只使用全样本非零行，poscounts 沿用 08b 的选择。
reference_ids <- function(x, method) {
  stopifnot(method %in% c("ratio","poscounts"))
  use <- if (method=="ratio") rowSums(x>0)==ncol(x) else rowSums(x)>0
  rownames(x)[use]
}
geom_mean <- function(z) exp(mean(log(z)))
estimate_panel <- function(x, ids, method, fixed) {
  m <- x[ids,,drop=FALSE]
  if (nrow(m)<2 || any(colSums(m>0)<2)) stop("每库至少需两条有读数的参照")
  raw <- estimateSizeFactorsForMatrix(m, type=method)
  stopifnot(all(is.finite(raw) & raw>0))
  # 因子共同比例不含样本间信息。让重估值与同一批固定因子具有相同的几何均值。
  list(raw=unname(raw), used=unname(raw*geom_mean(fixed)/geom_mean(raw)))
}
tokens <- function(x) {
  words <- trimws(strsplit(x,",",fixed=TRUE)[[1]])
  unique(words[nzchar(words)])
}
# 只匹配完整的家族标签。多标签取并集，缺少标签的序列只能按序列编号指定。
drop_ids <- function(meta, ids, families) {
  id <- tokens(ids)
  fam <- tokens(families)
  tags <- lapply(meta$families, tokens)
  if (!length(id) && !length(fam)) stop("参照排除条件不能为空")
  if (!all(id %in% meta$sequence_id) || !all(fam %in% unlist(tags))) stop("参照条件在原面板中不存在")
  matched <- vapply(tags, function(x) any(x %in% fam), logical(1))
  meta$sequence_id[matched | meta$sequence_id %in% id]
}
test_with_factors <- function(d, keep, factors) {
  s <- d$samples[keep,,drop=FALSE]
  by_grade <- list()
  for (grade in unique(d$meta$sequence_grade)) {
    x <- d$counts[d$meta$sequence_grade==grade,keep,drop=FALSE]
    fit <- fit_layer(x,s,factors)
    y <- test_pairs(fit,s,d$pairs,grade)
    y$fit_type <- attr(dispersionFunction(fit),"fitType")
    by_grade[[grade]] <- y
  }
  do.call(rbind,by_grade)
}
audit_stats <- function(y, main, fixed) {
  key <- function(z) paste(z$comparison,z$sequence_id,sep="\t")
  stopifnot(!anyDuplicated(key(y)),identical(key(y),key(fixed)))
  a <- main[match(key(y),key(main)),]
  stopifnot(identical(a$grade,y$grade),identical(a$n_bh,y$n_bh),identical(a$sequence_id,y$sequence_id))
  y$main_call <- a$call
  y$main_lfc <- a$log2FC
  y$delta_main <- y$log2FC - a$log2FC
  y$fixed_call <- fixed$call
  y$delta_fixed <- y$log2FC - fixed$log2FC
  y$delta_fixed_shrunk <- y$shrunk_log2FC - fixed$shrunk_log2FC
  y
}
audit_summary <- function(y) {
  do.call(rbind,lapply(split(y,list(y$grade,y$comparison),drop=TRUE),function(z) {
    key <- z$main_call %in% c("UP","DOWN")
    fixed_key <- z$fixed_call %in% c("UP","DOWN")
    data.frame(omitted=z$omitted[1],scenario=z$scenario[1],fit_type=z$fit_type[1],
      summary_rows(z),main_kept=sum(key & z$call==z$main_call),
      main_lost=sum(key & !z$priority),main_gained=sum(!key & z$priority),
      main_reverse=sum(key & z$priority & z$call!=z$main_call),
      changed_vs_fixed=sum(z$call!=z$fixed_call),
      priority_changed_vs_fixed=sum((fixed_key | z$priority) & z$fixed_call!=z$call),
      median_abs_delta_main=median(abs(z$delta_main),na.rm=TRUE),
      median_abs_delta_fixed=median(abs(z$delta_fixed),na.rm=TRUE))
  }))
}
