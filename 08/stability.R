# 08g 只汇总 08c、08d、08f，沿用每个序列在同一比较中的原方向和阈值。
source("tables.R")
source("reference_sets.R")

# 每个情景必须覆盖原检验全集。同一行有多份、比较方向错位或缺行都停止。
calls <- function(data, plans, main) {
  key <- function(x) paste(x$sequence_id,x$grade,x$comparison,x$numerator,x$denominator,x$n_bh,sep="\t")
  k <- key(main)
  block <- split(seq_len(nrow(data)),paste(data$omitted,data$scenario,sep="\t"))
  stopifnot(length(k)>0, !anyDuplicated(k), !anyDuplicated(plans), setequal(names(block),plans))
  vapply(plans, function(plan) {
    x <- data[block[[plan]],]
    id <- key(x)
    stopifnot(!anyDuplicated(id), setequal(id,k))
    x <- x[match(k,id),]
    stopifnot(identical(x$main_call,main$call))
    x$call
  }, character(length(k)), USE.NAMES=FALSE)
}

summarize_checks <- function(main,depth,refs,loo,sets,samples) {
  omit <- samples$sample[samples$group %in% names(which(table(samples$group)>=3))]
  stopifnot(length(omit)>0, !anyDuplicated(omit), nrow(sets)>0)
  scenarios <- c("fixed","clean",sets$scenario)
  modes <- c("fixed","refit","eligible","clean")
  ref <- calls(refs, paste("none",scenarios,sep="\t"), main)
  plans <- expand.grid(omitted=omit, scenario=modes, stringsAsFactors=FALSE)
  leave <- calls(loo, paste(plans$omitted,plans$scenario,sep="\t"), main)
  depth <- depth[depth$scenario=="clean_depth",]
  depth$omitted <- rep("none",nrow(depth))
  clean <- calls(depth, "none\tclean_depth", main)
  stopifnot(identical(ref[,1],main$call), identical(ref[,2],clean[,1]))

  # 同一比较保持 UP 或 DOWN 才计一次。无显著方向和未检验均不能算通过。
  priority <- main$call %in% c("UP","DOWN")
  ok <- cbind(ref,leave)==main$call & priority
  kind <- ifelse(startsWith(sets$scenario,"drop_"),"single",
                 ifelse(startsWith(sets$scenario,"family_"),"family","panels"))
  groups <- c("fixed","clean",kind,paste0(plans$scenario,"_loo"))
  out <- main[c("sequence_id","grade","comparison","log2FC","SE","shrunk_log2FC","padj","status","call")]
  for (g in c("clean","panels","fixed_loo","refit_loo","eligible_loo","clean_loo","single","family")) {
    out[[paste0(g,"_n")]] <- ifelse(priority,rowSums(ok[,groups==g,drop=FALSE]),"")
  }
  s1 <- !groups %in% c("clean","clean_loo")
  out$all_S1_scales <- as.integer(rowSums(ok[,s1,drop=FALSE])==sum(s1))
  out$all_scales <- as.integer(rowSums(ok)==ncol(ok))
  out
}

if (sys.nframe()==0L) {
  if (file.exists("normalization")) stop("normalization 已存在，未覆盖")
  read <- function(name) read_tab(paste0(name,".tsv"),TRUE)
  sets <- read("reference_sets")
  panel <- read("08f_references/original_panel")
  baseline <- make_sets(panel)
  # 自定义方案可以追加。逐一移出参照和多成员家族的基础扫描须完整。
  stopifnot(identical(panel,read("08f_samples/original_panel")),
            identical(panel$sequence_id,read("08b/reference_drop_pct")$sequence_id))
  for (field in names(baseline))
    stopifnot(identical(baseline[[field]],sets[[field]][match(baseline$scenario,sets$scenario)]))
  result <- summarize_checks(read("08c/all"),read("08d/all"),read("08f_references/all"),
                             read("08f_samples/all"),sets,read("08a/samples"))
  new_folder("normalization")
  write_tab(result,"normalization/stability.tsv")
  cat("序列 × 比较",nrow(result),"全尺度同向达标",sum(result$all_scales),"\n")
}
