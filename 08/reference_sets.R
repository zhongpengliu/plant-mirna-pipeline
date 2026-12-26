# 在 08 内单独运行。按 08b 实际参照表预生成排除方案，不读取差异显著性。
source("tables.R")
source("normalize_check.R")

make_sets <- function(panel) {
  ids <- panel$sequence_id
  stopifnot(length(ids)>=3, !anyDuplicated(ids))
  plan <- data.frame(scenario=paste0("drop_",ids), sequence_ids=ids, families="")
  tags <- lapply(panel$families, tokens)
  seen <- list()
  for (fam in sort(unique(unlist(tags)), method="radix")) {
    members <- which(vapply(tags, function(x) fam %in% x, logical(1)))
    if (length(members)<2 || any(vapply(seen, identical, logical(1), members))) next
    seen[[length(seen)+1L]] <- members
    plan <- rbind(plan, data.frame(scenario=paste0("family_",fam), sequence_ids="", families=fam))
  }
  plan
}

if (sys.nframe()==0L) {
  if (file.exists("reference_sets.tsv")) stop("reference_sets.tsv 已存在，未覆盖")
  a <- read_tab("08a/eligibility.tsv", TRUE)
  ids <- read_tab("08b/reference_drop_pct.tsv", TRUE)$sequence_id
  panel <- a[match(ids,a$sequence_id),]
  stopifnot(identical(ids,panel$sequence_id), all(panel$sequence_grade=="S1"), all(panel$scope=="TEST"))
  plan <- make_sets(panel)
  write_tab(plan, "reference_sets.tsv")
  cat("排除方案",nrow(plan),"个。运行 08f 前确认各库剩余参照足够。\n")
}
