# M04：重做教程表 2（n=1000），补充标准差和 95% CI 覆盖率。在服务器上运行：
#   Rscript M04_sim.R <重复次数> <核数> <输出.csv>
suppressPackageStartupMessages({library(parallel); library(tmle); library(SuperLearner)})
a <- commandArgs(TRUE); R <- as.integer(a[1]); cores <- as.integer(a[2]); out <- a[3]; n <- 1000
gen <- function(n, s) {                       # s = "A"：表 2 上半；"B"：表 2 下半（作者公开代码的设定）
  w1 <- rbinom(n,1,.5); w2 <- rbinom(n,1,.65); w3 <- round(runif(n,0,4)); w4 <- round(runif(n,0,5))
  if (s == "A") { e <- plogis(-5+.5*w2+.25*w3+.6*w4+.4*w2*w4); lp <- -1-.1*w1+.35*w2+.25*w3+.2*w4+.15*w2*w4
  } else        { e <- plogis(-5+.7*w1+.5*w2+.25*w3+.6*w4);    lp <- -1-.1*w1+.35*w2+.25*w3+.15*w2*w4 }
  A <- rbinom(n,1,e); data.frame(w1,w2,w3,w4,A,Y = rbinom(n,1,plogis(lp+A)))
}
truth <- list(A = c(.19290, 2.523), B = c(.22360, 2.575))
mor <- function(a,b) a*(1-b)/((1-a)*b)
summ <- function(a, b, D1, D0) { i <- D1-D0; k <- (1-b)/b/(1-a)^2*D1 - a/(1-a)/b^2*D0
  c(ate=a-b, se=sd(i)/sqrt(n), mor=mor(a,b), selog=sd(k)/sqrt(n)/mor(a,b)) }
lib2 <- c("SL.glm","SL.step","SL.glm.interaction")
lib3 <- c("SL.glm","SL.step","SL.step.interaction","SL.glm.interaction","SL.gam","SL.randomForest","SL.rpart")
pk <- function(d, lib) { f <- suppressWarnings(tmle(d$Y, d$A, d[,1:4], family="binomial", Q.SL.library=lib, g.SL.library=lib,
    V.Q=5, V.g=5, cvQinit=FALSE, prescreenW.g=FALSE, gbound=0.025))      # 不用新版包增加的外层交叉验证，贴近 2018 年的做法
  c(ate=f$estimates$ATE$psi, se=sqrt(f$estimates$ATE$var.psi), mor=f$estimates$OR$psi, selog=sqrt(f$estimates$OR$var.log.psi)) }
one <- function(r, s) { set.seed(1e5*(s=="B") + r); d <- gen(n, s)
  m <- glm(Y ~ ., binomial, d); Q <- fitted(m); Q1 <- predict(m, transform(d,A=1), type="response"); Q0 <- predict(m, transform(d,A=0), type="response")
  g <- fitted(glm(A ~ w1+w2+w3+w4, binomial, d)); H1 <- d$A/g; H0 <- (1-d$A)/(1-g)
  nai <- c(ate=NA, se=NA, mor=unname(exp(coef(m)["A"])), selog=unname(sqrt(vcov(m)["A","A"])))
  a1 <- mean(H1*(d$Y-Q1)+Q1); a0 <- mean(H0*(d$Y-Q0)+Q0)
  gc <- c(ate=mean(Q1-Q0), se=NA, mor=mor(mean(Q1),mean(Q0)), selog=NA)
  ai <- if (a1 < 1) summ(a1, a0, H1*(d$Y-Q1)+Q1-a1, H0*(d$Y-Q0)+Q0-a0) else c(ate=a1-a0, se=sd(H1*(d$Y-Q1)+Q1-H0*(d$Y-Q0)-Q0)/sqrt(n), mor=NA, selog=NA)
  ep <- coef(suppressWarnings(glm(d$Y ~ -1+H0+H1+offset(qlogis(Q)), family=binomial)))
  s0 <- plogis(qlogis(Q0)+ep[1]/(1-g)); s1 <- plogis(qlogis(Q1)+ep[2]/g)
  t1 <- summ(mean(s1), mean(s0), H1*(d$Y-s1)+s1-mean(s1), H0*(d$Y-s0)+s0-mean(s0))
  x <- rbind(nai, gc, ai, t1, pk(d, lib2), pk(d, lib3))
  data.frame(set=s, rep=r, est=c("naive","gcomp","aiptw","tmle1","tmle2","tmle3"), x, ey1=c(NA,mean(Q1),a1,mean(s1),NA,NA), gmin=min(g), row.names=NULL)
}
t0 <- Sys.time(); res <- NULL
for (s in c("A","B")) { z <- mclapply(1:R, function(r) try(one(r,s), silent=TRUE), mc.cores=cores, mc.preschedule=FALSE)
  bad <- sapply(z, inherits, "try-error"); cat(s, "失败", sum(bad), if (any(bad)) as.character(z[bad][[1]]), "\n"); res <- rbind(res, do.call(rbind, z[!bad])) }
write.csv(res, out, row.names=FALSE)
for (s in c("A","B")) { cat("\n设定", s, " 真值", truth[[s]], "\n"); for (e in unique(res$est)) { x <- res[res$set==s & res$est==e,]; T <- truth[[s]]
  cat(sprintf("%-6s ATE 均值 %.4f 偏倚 %+.4f 标准差 %.4f 平均SE %.4f 覆盖 %.3f | OR 均值 %.2f 中位数 %.2f 覆盖(log) %.3f | E[Y(1)]>1: %d\n", e, mean(x$ate), mean(x$ate)-T[1], sd(x$ate), mean(x$se),
    mean(abs(x$ate-T[1]) < 1.96*x$se), mean(x$mor,na.rm=TRUE), median(x$mor,na.rm=TRUE), mean(abs(log(x$mor/T[2])) < 1.96*x$selog, na.rm=TRUE), sum(x$ey1 > 1, na.rm=TRUE))) } }
print(Sys.time()-t0)
