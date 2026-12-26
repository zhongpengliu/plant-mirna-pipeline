# 08a 读取 07 的全长整数计数、序列等级和样本表。检查各层纳入数及过滤原因。
source("tables.R")
min_count <- 5L
x <- read_counts("../07/07b/counts.tsv")
a <- read_tab("../07/07a/mirna_sequences.tsv", TRUE)
s <- read_tab("../07/07c/summary.tsv", TRUE)
stopifnot(!anyDuplicated(a$sequence_id), !anyDuplicated(a$sequence),
          setequal(a$sequence_id, rownames(x)), !anyDuplicated(s$sample),
          setequal(s$sample, colnames(x)), all(nzchar(s$sample)), all(nzchar(s$group)),
          all(a$sequence_grade %in% c("S1","S2","S3")))
a <- a[match(rownames(x),a$sequence_id), ]
s <- s[match(colnames(x),s$sample), c("sample","group","clean","S1_pct_clean")]
s$clean <- as.numeric(s$clean)
stopifnot(all(is.finite(s$clean) & s$clean>0), all(colSums(x)<=s$clean),
          all(rowSums(x)==as.numeric(a$clean_total)))
groups <- unique(s$group)
if (length(groups)<2 || min(table(s$group))<2) stop("每个独立组至少需要 2 个生物学重复")

# 默认按矩阵中组的出现顺序两两比较。可用两列 contrasts.tsv 明确选择方向。
pairs <- if (file.exists("contrasts.tsv")) read_tab("contrasts.tsv", TRUE) else {
  p <- combn(groups,2)
  data.frame(numerator=p[1,], denominator=p[2,])
}
stopifnot(nrow(pairs)>0, identical(names(pairs), c("numerator","denominator")),
          all(unlist(pairs) %in% groups), all(pairs$numerator!=pairs$denominator))
pairs$comparison <- paste(pairs$numerator, pairs$denominator, sep="_vs_")
if (anyDuplicated(pairs$comparison)) stop("比较名称重复")

# 跨全体文库一次过滤。S3 只保留注释，后续留出不重新筛选。
a$min_samples <- max(2L,min(table(s$group)))
a$min_count <- min_count
a$n_ge_min <- rowSums(x>=min_count)
a$scope <- ifelse(a$sequence_grade=="S3","ARCHIVE",
           ifelse(rowSums(x)==0,"ALL_ZERO",ifelse(a$n_ge_min<a$min_samples,"LOW","TEST")))
if (file.exists("../07/07d/arms.tsv")) {
  arm <- read_tab("../07/07d/arms.tsv")
  stopifnot(setequal(arm$sequence_id,a$sequence_id), !anyNA(arm$te_nt))
  a$classified_te_overlap <- a$sequence_id %in% arm$sequence_id[arm$te_nt>0]
}
keep <- a$scope=="TEST"
if (sum(keep & a$sequence_grade=="S1")<2L) stop("S1 可用序列过少，无法估计参照")
new_folder("08a")
write_tab(a,"08a/eligibility.tsv")
write_tab(s,"08a/samples.tsv")
write_tab(pairs, "08a/contrasts.tsv")
write_matrix(x[keep,,drop=FALSE],"08a/counts.tsv")
print(table(a$sequence_grade,a$scope))
print(pairs)
