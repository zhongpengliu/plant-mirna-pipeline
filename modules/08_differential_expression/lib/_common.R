# 两个 R 脚本共用的矩阵读写；不单独运行，上传时不能省略。
read_matrix <- function(path) {
  x <- read.delim(path, row.names=1, check.names=FALSE, comment.char="", quote="")
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  stopifnot(!anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
  x
}

write_tsv <- function(x, path) {
  write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}

write_matrix <- function(x, path, id_name="feature_id") {
  result <- data.frame(rownames(x), x, check.names=FALSE)
  names(result)[1] <- id_name
  write_tsv(result, path)
}

check <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call.=FALSE)
}
