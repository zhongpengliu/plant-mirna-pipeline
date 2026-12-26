# 08f 小型测试。仅在 08/ 中运行，检查参照资格、归一尺度、精确家族匹配和错误输入。
source("tables.R")
source("model.R")
source("normalize_check.R")
x <- matrix(c(4,2,1,5, 2,6,1,8, 3,4,2,0, 4,6,3,0, 0,2,5,3), ncol=4, byrow=TRUE,
            dimnames=list(letters[1:5],paste0("sample",1:4)))
ids <- reference_ids(x,"ratio")
stopifnot(identical(ids,c("a","b")), identical(reference_ids(x[,-4],"ratio"),letters[1:4]))
orig <- estimateSizeFactorsForMatrix(x)
a <- estimate_panel(x,ids,"ratio",orig)
b <- estimate_panel(x,ids,"ratio",orig*3)
stopifnot(max(abs(a$used/orig-1))<1e-10, max(abs(b$used/orig-3))<1e-10)
# 没有全库非零序列时，沿用 08b 的 poscounts，检查与实际 DESeq2 对象的尺度一致。
z <- x
z[1,2] <- z[2,3] <- 0
d <- DESeqDataSetFromMatrix(z,data.frame(group=factor(c(1,1,2,2)),row.names=colnames(z)),~group)
sf <- sizeFactors(estimateSizeFactors(d,type="poscounts"))
p <- estimate_panel(z,reference_ids(z,"poscounts"),"poscounts",sf)
stopifnot(!length(reference_ids(z,"ratio")),max(abs(p$used/sf-1))<1e-10)
m <- data.frame(sequence_id=letters[1:5],families=c("A1","A10","B,A1","","B"))
stopifnot(identical(drop_ids(m,"","A1"),c("a","c")),
          identical(drop_ids(m,"c,d","B"),c("c","d","e")),
          inherits(try(drop_ids(m,"","unknown"),silent=TRUE),"try-error"),
          inherits(try(drop_ids(m,"",""),silent=TRUE),"try-error"),
          inherits(try(estimate_panel(x,"a","ratio",orig),silent=TRUE),"try-error"))
cat("PASS ratio / poscounts / scale / zero counts / exact family union / invalid input\n")
