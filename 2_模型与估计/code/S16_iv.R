# 第 16 章：程序 16.1–16.5 的最短复现，另加弱工具变量与断点回归的模拟（卷目录下运行）
source("../common/code/prep_nhefs.R")
d <- subset(nhefs, !is.na(wt82_71) & !is.na(price82)); d$Z <- as.numeric(d$price82 >= 1.5); cat("人数", nrow(d), " Z=1:", sum(d$Z), " Z=0:", sum(d$Z == 0), "\n")
m <- function(v) tapply(d[[v]], d$Z, mean); num <- diff(m("wt82_71")); den <- diff(m("qsmk")); print(round(c(m("wt82_71"), m("qsmk"), num = num, den = den, wald = num/den), 4))
suppressMessages(library(ivreg)); f <- ivreg(wt82_71 ~ qsmk | Z, data = d); print(round(c(coef(f)[2], confint(f)[2, ], F1 = summary(lm(qsmk ~ Z, d))$fstatistic[1]), 3))
## Anderson–Rubin 区间：检验 H(psi) = Y - psi A 与 Z 无关
ar <- function(p) { h <- d$wt82_71 - p*d$qsmk; summary(lm(h ~ d$Z))$coefficients[2, 4] }; g <- c(seq(-1e4, 1e4, 50)); pv <- sapply(g, ar); cat("AR 不拒绝的比例:", mean(pv > .05), range(g[pv > .05]), "\n"); gg <- seq(-300, 300, 1); pp <- sapply(gg, ar); cat("AR 拒绝的 psi (±300):", range(gg[pp < .05]), sum(pp < .05), "\n")
## 16.3 g 估计：psi = 2.396 时
print(round(coef(summary(glm(Z ~ I(wt82_71 - 2.396*qsmk), binomial, d)))[2, ], 4))
## 16.4 其他阈值
R <- t(sapply(c(1.5, 1.6, 1.7, 1.8, 1.9), function(k) { d$z <- as.numeric(d$price82 >= k); f <- ivreg(wt82_71 ~ qsmk | z, data = d); c(k = k, n1 = sum(d$z), den = unname(diff(tapply(d$qsmk, d$z, mean))), num = unname(diff(tapply(d$wt82_71, d$z, mean))), est = unname(coef(f)[2]), lo = confint(f)[2, 1], hi = confint(f)[2, 2], F = unname(summary(lm(qsmk ~ z, d))$fstatistic[1])) })); print(round(R, 4)); write.csv(R, "code/data/S16_price.csv", row.names = FALSE)
fx <- ivreg(wt82_71 ~ qsmk + sex + race + age + smokeintensity + smokeyrs + factor(exercise) + factor(active) + wt71 | Z + sex + race + age + smokeintensity + smokeyrs + factor(exercise) + factor(active) + wt71, data = d); print(round(c(coef(fx)[2], confint(fx)[2, ]), 2))
f1 <- function(z) summary(lm(qsmk ~ z, d))$fstatistic[1]
## 模拟 1：弱工具变量。A 连续，U 未测量，真效应 1；OLS 有偏
set.seed(16); sim <- function(pi, n = 500, direct = 0) { U <- rnorm(n); Z <- rnorm(n); A <- pi*Z + U + rnorm(n); Y <- A + U + direct*Z + rnorm(n); fs <- summary(lm(A ~ Z)); c(F = fs$fstatistic[[1]], iv = cov(Y, Z)/cov(A, Z), ols = cov(Y, A)/var(A)) }
W <- do.call(rbind, lapply(c(0.03, 0.1, 0.5), function(p) data.frame(pi = p, t(replicate(4000, sim(p)))))); print(aggregate(cbind(F, iv, ols) ~ pi, W, median)); print(aggregate(iv ~ pi, W, quantile, c(.025, .25, .75, .975))); write.csv(round(W, 4), "code/data/S16_weak.csv", row.names = FALSE)
## 断点回归：模拟
set.seed(163); n <- 1500; L <- runif(n, 55, 75); A <- as.numeric(L >= 65); Y0 <- 92 - 0.25*(L - 65); Y <- Y0 + 3*A + rnorm(n, 0, 2); r <- data.frame(L, A, Y); write.csv(round(r, 3), "code/data/S16_rdd.csv", row.names = FALSE)
for (h in c(1, 3, 10)) { s <- subset(r, abs(L - 65) < h); m1 <- lm(Y ~ A*I(L - 65), s); cat("带宽", h, "n", nrow(s), "两侧线性", round(c(coef(m1)[2], confint(m1)[2, ]), 2), " 均值差", round(diff(tapply(s$Y, s$A, mean)), 2), "\n") }
## 界：Y10 = 体重增加超过 10 kg
d$Y10 <- as.numeric(d$wt82_71 > 10); p <- function(a, y) tapply(d$qsmk == a & d$Y10 == y, d$Z, mean)
u1 <- mean(d$qsmk==1 & d$Y10==1); lo1 <- max(p(1,1)); hi1 <- 1 - max(p(1,0)); lo0 <- max(p(0,1)); hi0 <- 1 - max(p(0,0))
cat("只用数据的界", round(c(u1 - (mean(d$qsmk==0 & d$Y10==1) + mean(d$qsmk==1)), u1 + mean(d$qsmk==0) - mean(d$qsmk==0 & d$Y10==1)), 3), " 自然界", round(c(lo1 - hi0, hi1 - lo0), 3), " 宽", round(hi1 - lo0 - lo1 + hi0, 3), "风险", tapply(d$Y10, d$qsmk, mean), "\n"); print(rbind(p(1,1), p(1,0), p(0,1), p(0,0)))
