# 卷二收尾：一份数据、八种方法（卷目录下运行，8 个进程，约 1 分钟）
# 数据 1566 人；协变量与第 12–15 章相同；除匹配和工具变量外，区间都用同一批 1000 次自助样本的百分位数
suppressMessages({library(parallel); library(MatchIt); library(ivreg)}); RNGkind("L'Ecuyer-CMRG"); set.seed(2)
source("../common/code/prep_nhefs.R"); d <- nhefs.nmv
L <- ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) +
       factor(exercise) + factor(active) + wt71 + I(wt71^2)
six <- function(x) {
  A <- x$qsmk; Y <- x$wt82_71
  ps <- fitted(glm(update(L, qsmk ~ .), binomial, x)); x$ps <- ps
  mo <- lm(update(L, wt82_71 ~ qsmk + qsmk:smokeintensity + .), x)                       # 第 13 章的结局模型
  m1 <- predict(mo, transform(x, qsmk = 1)); m0 <- predict(mo, transform(x, qsmk = 0))
  mp <- lm(wt82_71 ~ qsmk * ps, x); r <- A - ps
  c(crude  = mean(Y[A == 1]) - mean(Y[A == 0]),
    reg    = unname(coef(lm(update(L, wt82_71 ~ qsmk + .), x))["qsmk"]),
    gform  = mean(m1 - m0),
    ipw    = weighted.mean(Y[A == 1], 1/ps[A == 1]) - weighted.mean(Y[A == 0], 1/(1 - ps[A == 0])),
    dr     = mean(m1 - m0 + A*(Y - m1)/ps - (1 - A)*(Y - m0)/(1 - ps)),
    gest   = sum(r*Y)/sum(r*A),
    ps     = mean(predict(mp, transform(x, qsmk = 1)) - predict(mp, transform(x, qsmk = 0))))
}
e <- six(d); B <- do.call(rbind, mclapply(1:1000, function(i) six(d[sample(nrow(d), replace = TRUE), ]), mc.cores = 8))
R <- data.frame(k = names(e), est = e, lo = apply(B, 2, quantile, .025), hi = apply(B, 2, quantile, .975), se = apply(B, 2, sd))
# 匹配：1:1 最近邻，卡钳 0.05；对子内相关的稳健标准误
d$ps <- fitted(glm(update(L, qsmk ~ .), binomial, d))
x <- match.data(matchit(update(L, qsmk ~ .), d, distance = d$ps, caliper = .05, std.caliper = FALSE)); f <- lm(wt82_71 ~ qsmk, x, weights = weights); s <- sqrt(sandwich::vcovCL(f, x$subclass)[2, 2])
R <- rbind(R, data.frame(k = "match", est = coef(f)[2], lo = coef(f)[2] - 1.96*s, hi = coef(f)[2] + 1.96*s, se = s)); cat("匹配对数", sum(x$qsmk), "/", sum(d$qsmk), "\n")
# 工具变量：出生州香烟价格是否高于 1.50 美元（1476 人）
v <- d[!is.na(d$price82), ]; v$Z <- as.integer(v$price82 >= 1.5); g <- ivreg(wt82_71 ~ qsmk | Z, data = v); ci <- confint(g)[2, ]
R <- rbind(R, data.frame(k = "iv", est = coef(g)[2], lo = ci[1], hi = ci[2], se = sqrt(vcov(g)[2, 2]))); cat("工具变量人数", nrow(v), "\n")
rownames(R) <- NULL; print(cbind(k = R$k, round(R[-1], 2))); write.csv(R, "code/data/V2_methods.csv", row.names = FALSE)
cat("自助样本中估计值的相关系数\n"); print(round(cor(B[, -1]), 2))
