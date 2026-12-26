# 08f 独立补充核查。输入 08a–08c。两种模式各自运行，均不改写主分析。
# samples 逐一留出样本，references 在全部样本中按表移除参照。
source("tables.R")
source("model.R")
source("normalize_check.R")
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || !args[1] %in% c("samples","references"))
  stop("用法：influence.R samples [组名 ...] 或 influence.R references 排除表.tsv")
mode <- args[1]
d <- analysis_inputs()
s <- d$samples
f <- get_factors(s)
main <- read_tab("08c/all.tsv")
method <- unique(f$method)
stopifnot(length(method)==1L)
x <- d$counts[d$meta$sequence_grade=="S1",,drop=FALSE]
panel <- reference_ids(x,method)
base_sf <- estimate_panel(x,panel,method,f$size_factor)
stopifnot(max(abs(base_sf$used/f$size_factor-1))<1e-8)

if (mode=="samples") {
  eligible <- names(which(table(s$group)>=3))
  groups <- if (length(args)>1) args[-1] else eligible
  if (!length(groups) || !all(groups %in% eligible)) stop("可留出的组至少需要三个独立样本")
  omissions <- which(s$group %in% groups)
} else {
  if (length(args)!=2) stop("请提供参照排除表")
  sets <- read_tab(args[2],TRUE)
  stopifnot(identical(names(sets),c("scenario","sequence_ids","families")),nrow(sets)>0,
            !anyDuplicated(sets$scenario),all(nzchar(sets$scenario)),!any(sets$scenario %in% c("fixed","clean")))
  meta <- d$meta[match(panel,d$meta$sequence_id),]
  excluded <- Map(function(ids,fam) drop_ids(meta,ids,fam),sets$sequence_ids,sets$families)
  if (any(length(panel)-lengths(excluded)<2)) stop("排除后参照过少")
  omissions <- 0L
}
out <- paste0("08f_",mode)
new_folder(out)
write_tab(d$meta[match(panel,d$meta$sequence_id),c("sequence_id","families","clean_total")],
          file.path(out,"original_panel.tsv"))
factors <- tests <- summaries <- list()
for (i in omissions) {
  keep <- seq_len(nrow(s))!=i
  omitted <- if (i==0) "none" else s$sample[i]
  fixed <- f$size_factor[keep]
  m <- x[,keep,drop=FALSE]
  plans <- list(fixed=panel)
  if (mode=="samples") {
    plans$refit <- panel
    plans$eligible <- reference_ids(m,method)
    plans$clean <- character()
  } else {
    plans$clean <- character()
    for (j in seq_len(nrow(sets))) plans[[sets$scenario[j]]] <- setdiff(panel,excluded[[j]])
  }
  for (scenario in names(plans)) {
    ids <- plans[[scenario]]
    cat("Omitted",omitted,"|",scenario,"| references",length(ids),"\n")
    sf <- switch(scenario,
       fixed=list(raw=fixed,used=fixed),
       clean=list(raw=f$clean_factor[keep],used=f$clean_factor[keep]),
       estimate_panel(m,ids,method,fixed))
    change <- 100*((sf$used/geom_mean(sf$used))/(fixed/geom_mean(fixed))-1)
    id <- length(factors)+1L
    factors[[id]] <- data.frame(omitted,scenario,sample=s$sample[keep],group=s$group[keep],
       n_panel=length(ids),added=paste(setdiff(ids,panel),collapse=","),
       removed=if(scenario=="clean") "" else paste(setdiff(panel,ids),collapse=","),
       fixed_factor=fixed,raw_factor=sf$raw,used_factor=sf$used,relative_change_pct=change)
    # 剩余样本未增加合格参照时，两种重估完全相同，直接复用。
    if (scenario=="eligible" && identical(ids,panel)) {
      y <- same_panel
    } else {
      y <- test_with_factors(d,keep,sf$used)
    }
    if (scenario=="fixed") fixed_fit <- y
    if (scenario=="refit") same_panel <- y
    row <- audit_stats(y,main,fixed_fit)
    row$omitted <- omitted
    row$scenario <- scenario
    tests[[id]] <- row
    summaries[[id]] <- audit_summary(row)
  }
}
write_tab(do.call(rbind,factors),file.path(out,"factors.tsv"))
write_tab(do.call(rbind,tests),file.path(out,"all.tsv"))
write_tab(do.call(rbind,summaries),file.path(out,"summary.tsv"))
cat("Completed",out,"\n")
