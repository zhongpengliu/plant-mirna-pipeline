# 08 共用读写。样本和序列编号保留原样，避免 001 变成 1。
read_tab <- function(file, text=FALSE) {
  d <- read.delim(file, check.names=FALSE, quote="", comment.char="", stringsAsFactors=FALSE,
                  fill=FALSE, row.names=NULL, na.strings=if (text) character() else "NA",
                  colClasses=if (text) "character" else NA)
  if (anyDuplicated(names(d)) || any(!nzchar(names(d)))) stop("重复或空白列名 ", file)
  d
}
# 已指定但断开的链接仍应报错，不能自动退回默认比较或视作未提供。
input_present <- function(path) file.exists(path) || isTRUE(nzchar(Sys.readlink(path),keepNA=TRUE))

# 逐库检查每层计数。整列错位时，单看每个序列的行和无法发现。
check_samples <- function(x, grades, s, release) {
  stopifnot(identical(s$sample,colnames(x)), !anyDuplicated(s$sample),
            all(nzchar(trimws(s$sample))), all(nzchar(trimws(s$group))),
            all(c("sample","group","clean","S1_reads","S2_reads","S3_reads") %in% names(s)))
  for (grade in c("S1","S2","S3")) {
    observed <- colSums(x[grades==grade,,drop=FALSE])
    if (!all(observed==as.numeric(s[[paste0(grade,"_reads")]])))
      stop("07b 与 07c 的逐库计数不符 ",grade)
  }
  # 单独接收 07 的交付表时可无放行表。全流程中直接核对当批 PASS 样本。
  if (input_present(release)) {
    r <- read_tab(release,TRUE)
    stopifnot(all(c("sample","group","clean","status") %in% names(r)),
              !anyDuplicated(r$sample), all(r$status %in% c("PASS","FAIL")))
    r <- r[r$status=="PASS",]
    if (!setequal(r$sample,s$sample) || !all(s[c("group","clean")]==r[match(s$sample,r$sample),c("group","clean")]))
      stop("02 放行表与 07c 的样本、分组或 Clean 总数不符")
  }
}

check_pairs <- function(pairs, groups) {
  stopifnot(identical(names(pairs),c("numerator","denominator","comparison")), nrow(pairs)>0,
            all(pairs$numerator %in% groups), all(pairs$denominator %in% groups),
            all(pairs$numerator!=pairs$denominator), !anyDuplicated(pairs$comparison),
            identical(pairs$comparison,paste(pairs$numerator,pairs$denominator,sep="_vs_")))
}
# 07d 可选。未评估为 NA，有完整注释时才区分重叠与零覆盖。
read_te_overlap <- function(ids, file) {
  unknown <- rep(NA, length(ids))
  if (!input_present(file)) {
    if (input_present(dirname(file))) stop("07d 目录存在但缺少 arms.tsv，请检查任务是否完成")
    return(unknown)
  }
  arm <- read_tab(file, TRUE)
  stopifnot(all(c("sequence_id","status","te_nt") %in% names(arm)),
            setequal(ids, arm$sequence_id))
  if (all(arm$status=="not_assessed") && all(arm$te_nt=="NA")) return(unknown)
  valid <- c("no_overlap","te_overlap","unknown_only","simple_only","other_only","unresolved_only","mixed")
  if (!all(arm$status %in% valid) || !all(grepl("^[0-9]+$",arm$te_nt)) ||
      any((arm$status=="te_overlap") != (as.numeric(arm$te_nt)>0)))
    stop("07d 的 TE 评估状态不一致或覆盖数无效")
  ids %in% arm$sequence_id[as.numeric(arm$te_nt)>0]
}
write_tab <- function(x, file) {
  write.table(x, file, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
}
write_matrix <- function(x, file) {
  write_tab(data.frame(sequence_id=rownames(x), x, check.names=FALSE), file)
}
new_folder <- function(path) {
  if (!dir.create(path, showWarnings=FALSE)) stop("输出目录已存在或无法创建，请换新目录运行 ", path)
}
read_counts <- function(file) {
  d <- read_tab(file, TRUE)
  stopifnot(names(d)[1]=="sequence_id", nrow(d)>0, ncol(d)>1, all(nzchar(d[[1]])), !anyDuplicated(d[[1]]))
  x <- as.matrix(d[-1])
  rownames(x) <- d[[1]]
  storage.mode(x) <- "double"
  if (!all(is.finite(x) & x>=0 & x<=.Machine$integer.max & x==floor(x))) stop("计数必须是非负整数")
  storage.mode(x) <- "integer"
  x
}
analysis_inputs <- function() {
  x <- read_counts("08a/counts.tsv")
  a <- read_tab("08a/eligibility.tsv", TRUE)
  a <- a[a$scope=="TEST", ]
  s <- read_tab("08a/samples.tsv", TRUE)
  s$clean <- as.numeric(s$clean)
  stopifnot(identical(a$sequence_id, rownames(x)), identical(s$sample, colnames(x)))
  pairs <- read_tab("08a/contrasts.tsv", TRUE)
  check_pairs(pairs, unique(s$group))
  list(counts=x, meta=a, samples=s, pairs=pairs)
}
