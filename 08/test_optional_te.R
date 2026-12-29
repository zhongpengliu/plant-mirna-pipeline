# 只在临时目录测试 07d 与 08a 的交接。完成后查看 PASS。
source("tables.R")
root <- tempfile()
dir.create(root)
file <- file.path(root, "07d", "arms.tsv")
ref <- file.path(root, "07a", "mirna_loci.tsv")
ids <- c("001", "017")
read_result <- function() read_te_overlap(ids, file)
invalid <- function() inherits(try(read_result(), silent=TRUE), "try-error")
stopifnot(identical(read_result(), c(NA,NA)))
dir.create(dirname(file))
stopifnot(invalid())
dir.create(dirname(ref))
loci <- data.frame(duplex_id=c("01","01","1","1"), arm=rep(c("5p","3p"),2),
                   sequence_id=rep(c("017","001"),2), locus_id=c("a","a","b","b"),
                   chrom="ctg1", strand="+", start=c(1,41,101,141), end=c(21,61,121,161))
write_tab(loci, ref)
arm <- data.frame(loci,status="not_assessed",te_nt="NA")
write_tab(arm, file)
stopifnot(identical(read_result(), c(NA,NA)))
write_tab(arm[-3,], file)
stopifnot(invalid())
arm$status <- c("no_overlap","no_overlap","te_overlap","no_overlap")
arm$te_nt <- c("0","0","8","0")
write_tab(arm[4:1,], file)
stopifnot(identical(read_result(), c(FALSE,TRUE)))
# 去掉唯一的 TE 阳性臂，仍然能看到全部序列 ID，必须报错。
for (bad in list(arm[-3,],arm[1:2,],rbind(arm,arm[3,]),transform(arm,start=start+1),
                 transform(arm,sequence_id=rev(sequence_id)),transform(arm,status="no_overlap"),
                 transform(arm,te_nt="NA"))) {
  write_tab(bad,file)
  stopifnot(invalid())
}
write_tab(arm, file)
write_tab(rbind(loci,loci[3,]),ref)
stopifnot(invalid())
cat("PASS optional TE / not assessed / shared sequence / arm identity and completeness\n")
