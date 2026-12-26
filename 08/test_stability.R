# 08g 合成情景。仅用 base R，不需真实样本。
source("stability.R")
panel <- data.frame(sequence_id=letters[1:4],families=c("X,Y","Y,X","","Z"))
sets <- make_sets(panel)
stopifnot(nrow(sets)==5, identical(sets$scenario[5],"family_X"))
samples <- data.frame(sample=LETTERS[1:5],group=c("A","A","A","B","B"))
main <- data.frame(sequence_id=letters[1:4],grade="S1",comparison="A_vs_B",
  numerator="A",denominator="B",n_bh="4",log2FC="",SE="",shrunk_log2FC="",padj="",
  status="OK",call=c("UP","DOWN","NS","UP"))
block <- function(plan,omit="none") data.frame(main,main_call=main$call,scenario=plan,omitted=omit)
refs <- do.call(rbind,lapply(c("fixed","clean",sets$scenario),block))
loo <- do.call(rbind,lapply(LETTERS[1:3],function(sample)
  do.call(rbind,lapply(c("fixed","refit","eligible","clean"),block,omit=sample))))
loo$call[loo$sequence_id=="b" & loo$scenario=="clean" & loo$omitted=="B"] <- "NS"
refs$call[refs$sequence_id=="d" & refs$scenario=="drop_a"] <- "DOWN"
check <- function(r=refs,l=loo) summarize_checks(main,block("clean_depth"),r,l,sets,samples)
y <- check(refs[nrow(refs):1,])
stopifnot(identical(y$all_S1_scales,c(1L,1L,0L,0L)),identical(y$all_scales,c(1L,0L,0L,0L)),
          y$single_n[4]=="3",y$clean_loo_n[2]=="2",y$panels_n[3]=="")
fails <- function(x) inherits(try(x,silent=TRUE),"try-error")
stopifnot(fails(check(refs[-1,])),fails(check(rbind(refs,refs[1,]))),
          fails(check(l=loo[loo$omitted!="C",])),fails(check(transform(refs,denominator="C"))))
cat("PASS 08g stability, distinct families, direction, row order, missing and duplicate tests\n")
