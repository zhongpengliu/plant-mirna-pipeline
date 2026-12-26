# 08e 汇总，不重新拟合。看 stability.tsv 和重点序列的留出敏感性。
source("tables.R")
source("plots.R")
y <- read_tab("08c/all.tsv")
alt <- read_tab("08d/all.tsv")
blocks <- split(alt,paste(alt$sequence_id,alt$comparison))
labels <- paste(y$sequence_id,y$comparison)
expected <- unique(alt$scenario[startsWith(alt$scenario,"drop_")])
stopifnot(!anyDuplicated(labels), setequal(labels,names(blocks)))
changes <- lapply(labels,function(id) {
  z <- blocks[[id]]
  cl <- z[z$scenario=="clean_depth",]
  loo <- z[startsWith(z$scenario,"drop_"),]
  stopifnot(nrow(cl)==1L,nrow(loo)==length(expected),setequal(loo$scenario,expected))
  idx <- which.max(abs(loo$delta_log2FC))
  data.frame(clean_call=cl$call,clean_delta=cl$delta_log2FC,clean_kept=cl$kept_direction,
      loo_n=nrow(loo),loo_kept=sum(loo$kept_direction),
      loo_peak_sample=if(length(idx)) sub("^drop_","",loo$scenario[idx]) else NA_character_,
      loo_peak_delta=if(length(idx)) loo$delta_log2FC[idx] else NA_real_,
      loo_sign_changes=sum(loo$sign_flip,na.rm=TRUE),
      all_checks=cl$kept_direction & nrow(loo)>0 & all(loo$kept_direction))
})
out <- cbind(y,do.call(rbind,changes))
summary_table <- do.call(rbind,lapply(split(out,list(out$grade,out$comparison),drop=TRUE),function(x){
  data.frame(grade=x$grade[1], comparison=x$comparison[1],priority=sum(x$priority),
    clean_kept=sum(x$clean_kept),loo_all_kept=sum(x$priority & x$loo_n>0 & x$loo_n==x$loo_kept),
    all_checks=sum(x$all_checks))
}))
new_folder("08e")
write_tab(out,"08e/stability.tsv")
write_tab(summary_table,"08e/summary.tsv")
print(summary_table,row.names=FALSE)
plot_qc()
for (g in unique(y$grade)) plot_tests(y[y$grade==g,],g)
plot_influence(alt)
