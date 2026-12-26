# 08c 正式分析。分层拟合所有组，保留异常值标记。看 summary.tsv 和 S1_priority.tsv。
source("tables.R")
source("model.R")
d <- analysis_inputs()
f <- get_factors(d$samples)
new_folder("08c")
out <- list()
for (grade in unique(d$meta$sequence_grade)) {
  x <- d$counts[d$meta$sequence_grade==grade,,drop=FALSE]
  fit <- fit_layer(x,d$samples,f$size_factor)
  y <- test_pairs(fit,d$samples,d$pairs,grade)
  cat(grade, "dispersion fit", attr(dispersionFunction(fit),"fitType"),"\n")
  saveRDS(fit,paste0("08c/",grade,"_model.rds"))
  write_matrix(assays(fit)[["cooks"]],paste0("08c/",grade,"_cooks.tsv"))
  a <- d$meta[match(y$sequence_id,d$meta$sequence_id),]
  y <- cbind(y, a[intersect(c("sequence","length","families","locus_grades","classified_te_overlap"),names(a))])
  write_tab(y[y$priority,],paste0("08c/",grade,"_priority.tsv"))
  out[[grade]] <- y
}
all_tests <- do.call(rbind,out)
write_tab(all_tests,"08c/all.tsv")
write_tab(summary_rows(all_tests),"08c/summary.tsv")
print(summary_rows(all_tests),row.names=FALSE)
