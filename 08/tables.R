# 08 共用读写。样本和序列编号保留原样，避免 001 变成 1。
read_tab <- function(file, text=FALSE) {
  read.delim(file, check.names=FALSE, quote="", comment.char="", stringsAsFactors=FALSE,
             na.strings=if (text) character() else "NA",
             colClasses=if (text) "character" else NA)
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
