# 执行 Rscript --vanilla test_handoff.R，仅在临时目录核对 02、07、08 的模拟表。
source("tables.R")
ids <- c("002","001","11","003")
s <- data.frame(sample=ids, group=c("1","01","1","01"), clean="20",
                S1_reads=c(8,6,7,5), S2_reads=2, S3_reads=0)
x <- rbind(v1=s$S1_reads,v2=rep(2,4))
colnames(x) <- ids
release <- tempfile()
check <- function(d=s) check_samples(x,c("S1","S2"),d,release)
fails <- function(code) inherits(try(code,silent=TRUE),"try-error")
check()
r <- data.frame(s[4:1,c("sample","group","clean")],status="PASS")
write_tab(r, release)
check()
stopifnot(fails(check(transform(s,S1_reads=rev(S1_reads)))), fails(check(transform(s,group="1"))))
write_tab(transform(r,status=c("PASS","PASS","FAIL","PASS")), release)
stopifnot(fails(check()))
p <- data.frame(numerator="01",denominator="1",comparison="01_vs_1")
check_pairs(p,s$group)
stopifnot(fails(check_pairs(p[0,],s$group)), fails(check_pairs(rbind(p,p),s$group)),
          fails(check_pairs(transform(p,comparison="1_vs_01"),s$group)))
# 08c 到 08d / 08e / 08f 的表同时含标识、数值和逻辑列。
file <- tempfile()
result <- data.frame(sequence_id=c("001","1"), sample=c("01","1"), group=c("1","01"),
                     numerator=c("01","1"), denominator=c("1","01"), cook_sample=c("01","1"),
                     log2FC=c(-2.5,2.5), padj=c(.01,NA), priority=c(TRUE,FALSE))
write_tab(result,file)
stopifnot(identical(read_tab(file),result))
# 数值矩阵中的样本可恰好名为 group，仍须读作数值列。
write_tab(data.frame(sequence_id="001",group=2.5),file)
matrix_data <- read_tab(file,ids="sequence_id")
stopifnot(identical(matrix_data$sequence_id,"001"),identical(matrix_data$group,2.5))
cat("PASS 02/07 sample identity, counts, missing grades and 08 comparison direction\n")
