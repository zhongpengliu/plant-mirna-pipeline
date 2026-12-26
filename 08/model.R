# 08c、08d 共用同一个模型。每个序列等级单独估计离散度，沿用 08b 的文库因子。
suppressPackageStartupMessages(library(DESeq2))
alpha <- 0.05
min_lfc <- 1

# 保留 NA。N 为 08a 固定的本层检验数，不能随 Cook 标记数缩小。
fixed_bh <- function(p) {
  q <- rep(NA_real_,length(p))
  ok <- is.finite(p)
  if (any(ok)) q[ok] <- p.adjust(p[ok],"BH",n=length(p))
  q
}
get_factors <- function(s) {
  f <- read_tab("08b/size_factors.tsv", TRUE)
  stopifnot(identical(s$sample,f$sample), identical(s$group,f$group))
  f$size_factor <- as.numeric(f$size_factor)
  f$clean_factor <- as.numeric(f$clean_factor)
  stopifnot(all(is.finite(f$size_factor) & f$size_factor>0),
            all(is.finite(f$clean_factor) & f$clean_factor>0))
  f
}
fit_layer <- function(x,s,factors) {
  stopifnot(identical(colnames(x),s$sample), ncol(x)==length(factors), min(table(s$group))>=2)
  if (sum(rowSums(x)>0)<2 || any(colSums(x)==0)) stop("本层缺少足够可拟合序列，或有空文库")
  # 内部组代码避免数字、符号等组名使系数含义不明确，输出始终使用原组名。
  group <- factor(paste0("G",match(s$group,unique(s$group))))
  dds <- DESeqDataSetFromMatrix(x,data.frame(group,row.names=s$sample),~group)
  sizeFactors(dds) <- factors
  DESeq(dds, test="Wald", minReplicatesForReplace=Inf, quiet=TRUE)
}

# 与 DESeq2 的单因子模型一致，只有组内至少 3 个重复才参与 Cook 异常判定。
cook_details <- function(dds) {
  z <- assays(dds)[["cooks"]]
  g <- dds$group
  eligible <- table(g)[as.character(g)]>=3
  cut <- qf(.99,nlevels(g),length(g)-nlevels(g))
  who <- rep(NA_character_,nrow(dds))
  if (any(eligible)) {
    a <- z[,eligible,drop=FALSE]
    ok <- rowSums(is.finite(a))>0
    a[!is.finite(a)] <- -Inf
    who[ok] <- colnames(a)[max.col(a[ok,,drop=FALSE],ties.method="first")]
  }
  data.frame(max_cook=mcols(dds)$maxCooks, cook_sample=who, cook_cutoff=cut)
}
# 正号表示 numerator 较高。Wald 的 P 值来自原始对比，apeglm 只收缩效应量。
test_pairs <- function(dds, s, pairs, grade) {
  codes <- setNames(as.character(dds$group),s$group)
  cd <- cook_details(dds)
  out <- list()
  for (i in seq_len(nrow(pairs))) {
    pair <- pairs[i,]
    num <- unname(codes[pair$numerator])
    den <- unname(codes[pair$denominator])
    w <- results(dds,contrast=c("group",num,den),independentFiltering=FALSE,alpha=alpha)
    ref <- dds
    ref$group <- relevel(ref$group,ref=den)
    ref <- nbinomWaldTest(ref,quiet=TRUE)
    coef_name <- paste0("group_",num,"_vs_",den)
    stopifnot(coef_name %in% resultsNames(ref))
    coef_result <- results(ref,name=coef_name,independentFiltering=FALSE)
    shrink <- lfcShrink(ref,coef=coef_name,res=coef_result,type="apeglm",quiet=TRUE)
    stopifnot(identical(rownames(w),rownames(shrink)))
    q <- fixed_bh(w$pvalue)
    effect <- shrink$log2FoldChange
    both_zero <- rowSums(counts(dds)[,dds$group %in% c(num,den),drop=FALSE])==0
    effect[both_zero & w$baseMean>0] <- 0
    # 若比较双方均无计数，保留 DESeq2 contrast 的零效应约定，并标记。
    status <- rep("OK",length(q))
    status[both_zero] <- "ZERO_BOTH"
    status[is.na(q)] <- "NO_TEST"
    status[is.na(q) & is.finite(cd$max_cook) & cd$max_cook>cd$cook_cutoff] <- "COOK"
    status[w$baseMean==0] <- "ALL_ZERO"
    sig <- is.finite(q) & q<alpha
    key <- sig & is.finite(effect) & abs(effect)>=min_lfc
    call <- ifelse(is.na(q),"UNTESTED", ifelse(!sig,"NS",
                   ifelse(!is.finite(effect),"NO_SHRINK",ifelse(!key,"FDR_ONLY",
                   ifelse(effect>0,"UP","DOWN")))))
    y <- counts(dds,normalized=TRUE)
    out[[i]] <- data.frame(sequence_id=rownames(dds), grade=grade,
      comparison=pair$comparison,numerator=pair$numerator,denominator=pair$denominator,
      n_bh=nrow(dds),baseMean=w$baseMean,mean_num=rowMeans(y[,dds$group==num,drop=FALSE]),
      mean_den=rowMeans(y[,dds$group==den,drop=FALSE]),log2FC=w$log2FoldChange,SE=w$lfcSE,
      stat=w$stat,pvalue=w$pvalue,padj=q,shrunk_log2FC=effect,posterior_sd=shrink$lfcSE,
      cd,status=status,significant=sig,priority=key,call=call)
  }
  do.call(rbind,out)
}
summary_rows <- function(y) {
  out <- lapply(split(y,list(y$grade,y$comparison),drop=TRUE),function(z) {
    data.frame(grade=z$grade[1],comparison=z$comparison[1],tested=nrow(z),
      evaluated=sum(is.finite(z$padj)),no_test=sum(is.na(z$padj)),cook=sum(z$status=="COOK"),
      fdr05=sum(z$significant),priority=sum(z$priority),
      up=sum(z$call=="UP",na.rm=TRUE),down=sum(z$call=="DOWN",na.rm=TRUE))
  })
  do.call(rbind,out)
}
