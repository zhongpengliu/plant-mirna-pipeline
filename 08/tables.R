# 08 共用读写。样本和序列编号保留原样，避免 001 变成 1。
read_tab <- function(file, text=FALSE) {
  read.delim(file, check.names=FALSE, quote="", comment.char="", stringsAsFactors=FALSE,
             na.strings=if (text) character() else "NA",
             colClasses=if (text) "character" else NA)
}
# 07d 可选。未评估为 NA，有完整注释时才区分重叠与零覆盖。
read_te_overlap <- function(ids, file) {
  unknown <- rep(NA, length(ids))
  if (!file.exists(file)) {
    if (dir.exists(dirname(file))) stop("07d 目录存在但缺少 arms.tsv，请检查任务是否完成")
    return(unknown)
  }
  arm <- read_tab(file, TRUE)
  stopifnot(all(c("sequence_id","status","te_nt") %in% names(arm)),
            setequal(ids, arm$sequence_id))
  if (all(arm$status=="not_assessed") && all(arm$te_nt=="NA")) return(unknown)
  if (any(arm$status=="not_assessed") || !all(grepl("^[0-9]+$",arm$te_nt)))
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
  stopifnot(names(d)[1]=="sequence_id", !anyDuplicated(names(d)), !anyDuplicated(d[[1]]))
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
  list(counts=x, meta=a, samples=s, pairs=read_tab("08a/contrasts.tsv", TRUE))
}
