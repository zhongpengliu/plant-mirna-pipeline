# 从 08 目录运行，使用小型模拟矩阵，不读取项目样本或执行其他模块。
source("tables.R")
source("model.R")
stopifnot(isTRUE(all.equal(fixed_bh(c(.01,NA,.04,.2)), c(.04,NA,.08,.8/3))),
          all(is.na(fixed_bh(c(NA,NA)))))
set.seed(11)
s <- data.frame(sample=paste0("lib",1:7),group=rep(c("01","control-A","H"),c(2,2,3)))
x <- matrix(rnbinom(120*7,mu=seq(20,240,length.out=120),size=4),ncol=7,
            dimnames=list(paste0("seq",1:120),s$sample))
x[1,] <- c(400,405,20,18,60,67,69)
x[2,] <- c(0,0,0,0,53,50,62)
x[3,] <- c(0,0,0,0,0,0,0)
p <- data.frame(numerator=c("01","control-A"),denominator=c("control-A","01"),
                comparison=c("forward","reverse"))
fit <- fit_layer(x,s,rep(1,7))
z <- test_pairs(fit,s,p,"S1")
a <- z[z$comparison=="forward",]
b <- z[z$comparison=="reverse",]
stopifnot(a$log2FC[1]>3, a$shrunk_log2FC[1]>0, b$shrunk_log2FC[1]<0,
          max(abs(a$log2FC+b$log2FC),na.rm=TRUE)<1e-6,
          a$status[2]=="ZERO_BOTH",a$status[3]=="ALL_ZERO",is.na(a$padj[3]),
          all(a$n_bh==nrow(x)),all(na.omit(a$cook_sample) %in% s$sample[5:7]))
# 每组两库的情形仍可拟合，但没有样本达到 Cook 标记要求。
fit2 <- fit_layer(x[-c(2,3),1:4],s[1:4,],rep(1,4))
stopifnot(all(is.na(cook_details(fit2)$cook_sample)))
cat("PASS  fixed BH / contrast direction / zero counts / 2+2 and 2+2+3 libraries\n")
