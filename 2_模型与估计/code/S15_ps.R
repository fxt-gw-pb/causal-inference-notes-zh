# 第 15 章：程序 15.1–15.4 的最短复现，另加倾向评分匹配（卷目录下运行）
source("../common/code/prep_nhefs.R"); n <- nhefs
L <- ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) +
       factor(exercise) + factor(active) + wt71 + I(wt71^2)
## 15.1 结局回归
m <- lm(update(L, wt82_71 ~ qsmk * smokeintensity + .), n)
eff <- function(v) { k <- c("qsmk", "qsmk:smokeintensity"); x <- c(1, v); e <- sum(x*coef(m)[k]); s <- sqrt(drop(x %*% vcov(m)[k, k] %*% x)); round(c(e, e - 1.96*s, e + 1.96*s), 2) }
print(rbind(`5 支` = eff(5), `40 支` = eff(40)))
m2 <- lm(update(L, wt82_71 ~ qsmk + .), n); print(round(c(coef(m2)["qsmk"], confint(m2)["qsmk", ]), 2))
## 15.2 倾向评分（1629 人）
n$ps <- fitted(glm(update(L, qsmk ~ .), binomial, n))
print(n[c(which.min(n$ps), which.max(n$ps)), c("seqn", "ps", "qsmk")]); print(tapply(n$ps, n$qsmk, mean))
print(n[n$seqn %in% c(22005, 1089, 1088), c("seqn", "ps", "qsmk", "age", "smokeyrs")])
hi <- n$qsmk == 1 & n$ps > max(n$ps[n$qsmk == 0]); print(n[hi, c("seqn", "ps", "age", "smokeyrs", "smokeintensity", "wt71")]); cat("未戒烟者最大:", max(n$ps[n$qsmk==0]), "\n")
print(table(n$age > 50 & n$smokeyrs < 10, n$qsmk)); print(n[n$age > 50 & n$smokeyrs < 10, c("seqn","age","smokeyrs","ps","qsmk")])
## 15.3 按十分位数分层
n$dec <- cut(n$ps, quantile(n$ps, 0:10/10), labels = 1:10, include.lowest = TRUE); d <- n[n$cens == 0, ]
T <- do.call(rbind, lapply(1:10, function(k) { x <- d[d$dec == k, ]; t <- t.test(x$wt82_71[x$qsmk == 1], x$wt82_71[x$qsmk == 0])
  data.frame(k, n1 = sum(x$qsmk), n0 = sum(!x$qsmk), e = -diff(t$estimate), lo = t$conf.int[1], hi = t$conf.int[2], ps1 = mean(x$ps[x$qsmk==1]), ps0 = mean(x$ps[x$qsmk==0])) })); print(round(T, 3)); write.csv(T, "code/data/S15_decile.csv", row.names = FALSE)
m3 <- lm(wt82_71 ~ qsmk + dec, d); print(round(c(coef(m3)["qsmk"], confint(m3)["qsmk", ]), 2))
m4 <- lm(wt82_71 ~ qsmk + ps, d); print(round(c(coef(m4)["qsmk"], confint(m4)["qsmk", ]), 2))
m5 <- lm(wt82_71 ~ qsmk + splines::ns(ps, 4), d); print(round(c(coef(m5)["qsmk"], confint(m5)["qsmk", ]), 2))
## 15.4 标准化
std <- function(x) { x$ps <- fitted(glm(update(L, qsmk ~ .), binomial, x)); m <- lm(wt82_71 ~ qsmk * ps, x); mean(predict(m, transform(x, qsmk = 1)) - predict(m, transform(x, qsmk = 0))) }
set.seed(15); b <- replicate(1000, std(n[sample(nrow(n), replace = TRUE), ])); e <- std(n); cat("标准化:", round(c(e, e - 1.96*sd(b), e + 1.96*sd(b)), 2), "\n")
## 匹配：1:1 最近邻，卡钳 0.05（倾向评分尺度）
suppressMessages(library(MatchIt))
mt <- function(cal) { M <- matchit(update(L, qsmk ~ .), d, distance = d$ps, caliper = cal, std.caliper = FALSE); x <- match.data(M); f <- lm(wt82_71 ~ qsmk, x, weights = weights)
  V <- sandwich::vcovCL(f, x$subclass); b <- coef(f)[2]; s <- sqrt(V[2, 2]); c(cal = cal, pairs = sum(x$qsmk), est = b, lo = b - 1.96*s, hi = b + 1.96*s) }
R <- t(sapply(c(0.0005, 0.001, 0.005, 0.01, 0.05, 0.2), mt)); print(round(R, 3))
M <- matchit(update(L, qsmk ~ .), d, distance = d$ps, caliper = 0.05, std.caliper = FALSE); x <- match.data(M)
prof <- function(z) c(n = nrow(z), age = mean(z$age), yrs = mean(z$smokeyrs), cig = mean(z$smokeintensity), men = mean(z$sex == 0), ps = mean(z$ps)); print(round(rbind(all = prof(d), treated = prof(d[d$qsmk==1,]), untreated = prof(d[d$qsmk==0,]), matched = prof(x)), 2))
write.csv(data.frame(ps = d$ps, qsmk = d$qsmk, matched = d$seqn %in% x$seqn, Y = d$wt82_71, smokeintensity = d$smokeintensity, age = d$age), "code/data/S15_ps.csv", row.names = FALSE)
## 同一倾向评分、不同的 L
print(d[abs(d$ps - 0.2) < 0.0006, c("seqn", "ps", "qsmk", "sex", "age", "smokeintensity", "smokeyrs", "wt71", "exercise")])
## 15.5 医院的例子：把只影响治疗的变量放进倾向评分模型
set.seed(155); sim <- function(N = 1000) { H <- rbinom(N, 1, .5); X <- rnorm(N); A <- rbinom(N, 1, plogis(qlogis(.97)*(2*H - 1) + 0.5*X)); Y <- 1*A + X + rnorm(N)
  ip <- function(p) weighted.mean(Y[A==1], 1/p[A==1]) - weighted.mean(Y[A==0], 1/(1-p[A==0])); c(noH = ip(fitted(glm(A ~ X, binomial))), H = ip(fitted(glm(A ~ X + H, binomial)))) }
suppressWarnings(S <- t(replicate(1000, sim()))); print(rbind(mean = colMeans(S), sd = apply(S, 2, sd))); write.csv(round(S, 4), "code/data/S15_hosp.csv", row.names = FALSE)
