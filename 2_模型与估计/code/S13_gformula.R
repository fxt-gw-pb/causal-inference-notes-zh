# 第 13 章：程序 13.1–13.4 的最短复现，另加细节要点 13.2、技术要点 13.2–13.3 的双重稳健估计量（卷目录下运行）
source("../common/code/prep_nhefs.R")
n <- nhefs
f <- wt82_71 ~ qsmk * smokeintensity + sex + race + age + I(age^2) + factor(education) + I(smokeintensity^2) +
     smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2)

## 13.1 结局模型（只用未删失的 1566 人）
m <- lm(f, n); u <- n$cens == 0
cat("24770 号的预测值:", round(predict(m, n[n$seqn == 24770, ]), 2), "\n"); print(summary(predict(m, n)[u])); print(summary(n$wt82_71[u]))
cat("戒烟系数与乘积项:", round(coef(m)[c("qsmk", "qsmk:smokeintensity")], 3), "\n")

## 13.2 表 2.2 的 20 人
L <- rep(0:1, c(8, 12)); A <- c(0,0,0,0,1,1,1,1,0,0,0,1,1,1,1,1,1,1,1,1); Y <- c(0,1,0,0,0,0,0,1,1,1,0,1,1,1,1,1,1,0,0,0)
m20 <- lm(Y ~ A * L); cat("20 人的标准化均值:", mean(predict(m20, data.frame(A = 0, L))), mean(predict(m20, data.frame(A = 1, L))), "\n")

## 13.3 标准化：对全部 1629 人预测两次再平均
std <- function(dat, form = f, pop = dat) { m <- lm(form, dat); c(mean(predict(m, transform(pop, qsmk = 0))), mean(predict(m, transform(pop, qsmk = 1)))) }
e <- std(n); cat("标准化均值:", round(e, 3), " 差:", round(diff(e), 3), "\n")
cat("只对 1566 人平均:", round(std(n, pop = n[u, ]), 3), round(diff(std(n, pop = n[u, ])), 3), "\n")
cat("分性别（男、女）:", round(c(diff(std(n, pop = subset(n, sex == 0))), diff(std(n, pop = subset(n, sex == 1)))), 2), "\n")
cat("接受治疗者 / 未接受治疗者中的效应:", round(c(diff(std(n, pop = subset(n, qsmk == 1))), diff(std(n, pop = subset(n, qsmk == 0)))), 2), "\n")

## 13.4 自助法（1000 次）
set.seed(13); b <- t(replicate(1000, { x <- n[sample(nrow(n), replace = TRUE), ]; e <- std(x); c(e, diff(e)) }))
se <- apply(b, 2, sd); est <- c(e, diff(e))
print(round(cbind(est, se, lo = est - 1.96*se, hi = est + 1.96*se), 2)); cat("百分位数区间:", round(quantile(b[, 3], c(.025, .975)), 2), "\n")
for (R in c(50, 200, 500, 1000)) cat("前", R, "次的 SE:", round(sd(b[1:R, 3]), 3), "\n")
write.csv(data.frame(diff = round(b[, 3], 4)), "code/data/S13_boot.csv", row.names = FALSE)

## 双重稳健：不考虑删失，1566 人
d <- nhefs.nmv
ps <- fitted(glm(qsmk ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2), binomial, d))
md <- lm(f, d); b1 <- predict(md, transform(d, qsmk = 1)); b0 <- predict(md, transform(d, qsmk = 0)); A <- d$qsmk; Y <- d$wt82_71
aipw <- mean(b1 + A/ps*(Y - b1)) - mean(b0 + (1-A)/(1-ps)*(Y - b0))
d$R <- ifelse(A == 1, 1/ps, -1/(1-ps))                     # 细节要点 13.2：一个“巧妙协变量”
m1 <- lm(update(f, . ~ . + R), d)
dr1 <- mean(predict(m1, transform(d, qsmk = 1, R = 1/ps)) - predict(m1, transform(d, qsmk = 0, R = -1/(1-ps))))
d$R1 <- A/ps; d$R0 <- (1-A)/(1-ps); m2 <- lm(update(f, . ~ . + R1 + R0), d)
dr2 <- mean(predict(m2, transform(d, qsmk = 1, R1 = 1/ps, R0 = 0)) - predict(m2, transform(d, qsmk = 0, R1 = 0, R0 = 1/(1-ps))))
ipw <- weighted.mean(Y[A==1], 1/ps[A==1]) - weighted.mean(Y[A==0], 1/(1-ps[A==0]))
cat("标准化", round(mean(b1 - b0), 3), " IPW", round(ipw, 3), " AIPW", round(aipw, 3), " 代入 1 个协变量", round(dr1, 3), " 2 个协变量", round(dr2, 3), " theta:", coef(m1)["R"], "\n")

## 故意把治疗模型或结局模型设定错误（不含任何混杂因素），看 AIPW 的结果
ps0 <- rep(mean(A), nrow(d)); mb <- lm(wt82_71 ~ qsmk, d); c1 <- predict(mb, transform(d, qsmk = 1)); c0 <- predict(mb, transform(d, qsmk = 0))
AI <- function(p, x1, x0) mean(x1 + A/p*(Y - x1)) - mean(x0 + (1-A)/(1-p)*(Y - x0))
cat("AIPW：都对", round(AI(ps, b1, b0), 2), " 治疗模型错", round(AI(ps0, b1, b0), 2), " 结局模型错", round(AI(ps, c1, c0), 2), " 都错", round(AI(ps0, c1, c0), 2), "\n")
write.csv(data.frame(qsmk = A, Y, b1, b0, smokeintensity = d$smokeintensity), "code/data/S13_pred.csv", row.names = FALSE)
write.csv(data.frame(seqn = n$seqn, p0 = predict(m, transform(n, qsmk = 0)), p1 = predict(m, transform(n, qsmk = 1)), qsmk = n$qsmk, Y = n$wt82_71), "code/data/S13_all.csv", row.names = FALSE)
## 稳健性：不同结局模型
suppressMessages(library(splines))
alt <- list(主分析 = f, 只有主效应 = wt82_71 ~ qsmk + sex + race + age + factor(education) + smokeintensity + smokeyrs + factor(exercise) + factor(active) + wt71,
  样条 = wt82_71 ~ qsmk * ns(smokeintensity, 3) + sex + race + ns(age, 4) + factor(education) + ns(smokeyrs, 4) + factor(exercise) + factor(active) + ns(wt71, 4),
  与治疗全部交互 = wt82_71 ~ qsmk * (sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2)), 不调整 = wt82_71 ~ qsmk)
for (k in names(alt)) cat(k, round(diff(std(n, alt[[k]])), 3), "\n")
