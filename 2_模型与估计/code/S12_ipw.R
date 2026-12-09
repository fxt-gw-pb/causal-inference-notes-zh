# 第 12 章：程序 12.1–12.7 的最短复现（卷目录下运行）
source("../common/code/prep_nhefs.R")
suppressMessages(library(geepack))
d <- nhefs.nmv
L <- ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) +
       smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2)      # 9 个混杂因素
gee <- function(f, data, w, fam = gaussian()) {                      # 加权拟合 + 稳健方差
  data$.w <- w; m <- geeglm(f, data = data, weights = .w, id = seqn, family = fam, corstr = "independence")
  s <- coef(summary(m)); cbind(估计 = s[, 1], 下限 = s[, 1] - 1.96 * s[, 2], 上限 = s[, 1] + 1.96 * s[, 2], SE = s[, 2]) }

## 12.1 描述与粗比较
m0 <- lm(wt82_71 ~ qsmk, d); print(round(cbind(coef(m0), confint(m0)), 2)); print(tapply(d$wt82_71, d$qsmk, mean))
tab <- sapply(split(d, d$qsmk), function(x) c(age = mean(x$age), men = 100*mean(x$sex == 0), white = 100*mean(x$race == 0),
   univ = 100*mean(x$education == 5), wt = mean(x$wt71), cig = mean(x$smokeintensity), yrs = mean(x$smokeyrs),
   noex = 100*mean(x$exercise == 2), inact = 100*mean(x$active == 2)))
print(round(tab[, c("1", "0")], 1))
print(table(d$qsmk)); cat(">50 岁:", round(tapply(d$age > 50, d$qsmk, mean), 3), "\n")

## 12.2 非稳定化权重
ps <- fitted(glm(update(L, qsmk ~ .), binomial, d))
w  <- ifelse(d$qsmk == 1, 1/ps, 1/(1 - ps)); cat("W 范围与均值:", round(c(range(w), mean(w)), 2), "\n")
print(round(gee(wt82_71 ~ qsmk, d, w), 2))

## 12.3 稳定化权重
p1 <- mean(d$qsmk); sw <- ifelse(d$qsmk == 1, p1/ps, (1 - p1)/(1 - ps)); cat("SW:", round(c(range(sw), mean(sw)), 2), "\n")
print(round(gee(wt82_71 ~ qsmk, d, sw), 2))
print(with(d, table(age[race==0 & sex==1 & age %in% 64:70], qsmk[race==0 & sex==1 & age %in% 64:70])))

## 12.4 连续治疗：吸烟强度的变化
s <- subset(d, smokeintensity <= 25); cat("n =", nrow(s), "\n")
fd <- lm(update(L, smkintensity82_71 ~ .), s); fn <- lm(smkintensity82_71 ~ 1, s)
swc <- dnorm(s$smkintensity82_71, fitted(fn), sigma(fn)) / dnorm(s$smkintensity82_71, fitted(fd), sigma(fd))
cat("SW 连续:", round(c(range(swc), mean(swc)), 2), "\n")
b <- gee(wt82_71 ~ smkintensity82_71 + I(smkintensity82_71^2), s, swc); print(round(b, 3))
s$.w <- swc; mc <- geeglm(wt82_71 ~ smkintensity82_71 + I(smkintensity82_71^2), data = s, weights = .w, id = seqn)
for (a in c(0, 20)) { x <- c(1, a, a^2); e <- sum(x*coef(mc)); se <- sqrt(drop(x %*% vcov(mc) %*% x)); cat("a =", a, round(c(e, e-1.96*se, e+1.96*se), 1), "\n") }
x <- c(0, 20, 400); e <- sum(x*coef(mc)); se <- sqrt(drop(x %*% vcov(mc) %*% x)); cat("差:", round(c(e, e-1.96*se, e+1.96*se), 1), "\n")

## 12.5 边际结构 logistic 模型（死亡）
print(round(exp(gee(death ~ qsmk, d, sw, binomial())[2, 1:3]), 2))

## 12.6 效应修饰（性别）
pv <- fitted(glm(qsmk ~ sex, binomial, d)); swv <- ifelse(d$qsmk == 1, pv/ps, (1 - pv)/(1 - ps))
print(round(gee(wt82_71 ~ qsmk * sex, d, swv), 2)); cat("sd:", sd(sw), sd(swv), "\n")

## 12.7 删失权重（1629 人）
n <- nhefs; print(round(100*tapply(n$cens, n$qsmk, mean), 1)); print(tapply(n$wt71, n$cens, mean))
pa <- fitted(glm(update(L, qsmk ~ .), binomial, n)); p1n <- mean(n$qsmk)
swA <- ifelse(n$qsmk == 1, p1n/pa, (1 - p1n)/(1 - pa))
pc  <- fitted(glm(update(L, (1 - cens) ~ qsmk + .), binomial, n)); pcn <- fitted(glm((1 - cens) ~ qsmk, binomial, n))
swC <- pcn/pc; k <- n$cens == 0; swAC <- (swA*swC)[k]
cat("SW^{A,C}:", round(c(range(swAC), mean(swAC)), 2), "\n"); print(round(gee(wt82_71 ~ qsmk, n[k, ], swAC), 2))
wAC <- ifelse(n$qsmk == 1, 1/pa, 1/(1 - pa)) / pc; cat("非稳定化 W^C 之和:", sum((1/pc)[k]), " SW^C 之和:", sum(swC[k]), "\n")

## 三种标准误：朴素、稳健、自助法（权重重新估计）
set.seed(12)
bs <- replicate(1000, { x <- d[sample(nrow(d), replace = TRUE), ]
  p <- fitted(glm(update(L, qsmk ~ .), binomial, x)); ww <- ifelse(x$qsmk == 1, 1/p, 1/(1-p))
  coef(lm(wt82_71 ~ qsmk, x, weights = ww))[2] })
d$w <- w; naive <- coef(summary(lm(wt82_71 ~ qsmk, d, weights = w)))[2, 2]
# 三明治方差（把权重当作已知）
rob <- gee(wt82_71 ~ qsmk, d, w)[2, 4]
cat("SE 朴素/稳健/自助:", round(c(naive, rob, sd(bs)), 3), " 自助 95%:", round(quantile(bs, c(.025, .975)), 2), "\n")

## 供画图
write.csv(data.frame(qsmk = d$qsmk, ps, w, sw, sex = d$sex, age = d$age), "code/data/S12_weights.csv", row.names = FALSE)
# 标准化均数差（SMD）：加权前后
X <- model.matrix(~ sex + race + age + factor(education) + smokeintensity + smokeyrs + factor(exercise) + factor(active) + wt71 - 1, d)
X <- cbind(sex = d$sex, race = d$race, age = d$age, sapply(1:5, function(k) d$education == k), smokeintensity = d$smokeintensity, smokeyrs = d$smokeyrs,
           sapply(0:2, function(k) d$exercise == k), sapply(0:2, function(k) d$active == k), wt71 = d$wt71)
colnames(X)[4:8] <- paste0("edu", 1:5); colnames(X)[11:13] <- paste0("ex", 0:2); colnames(X)[14:16] <- paste0("act", 0:2)
smd <- function(v, wt) { a <- d$qsmk == 1; m1 <- weighted.mean(v[a], wt[a]); m0 <- weighted.mean(v[!a], wt[!a]); (m1 - m0)/sqrt((var(v[a]) + var(v[!a]))/2) }
S <- data.frame(var = colnames(X), raw = apply(X, 2, smd, wt = rep(1, nrow(d))), ipw = apply(X, 2, smd, wt = w)); rownames(S) <- NULL; S
write.csv(S, "code/data/S12_smd.csv", row.names = FALSE)
g <- seq(-30, 40, 1); P <- cbind(1, g, g^2); e <- drop(P %*% coef(mc)); se <- sqrt(rowSums((P %*% vcov(mc)) * P))
un <- lm(wt82_71 ~ smkintensity82_71 + I(smkintensity82_71^2), s)
write.csv(data.frame(a = g, e, lo = e - 1.96*se, hi = e + 1.96*se, un = drop(P %*% coef(un))), "code/data/S12_dose.csv", row.names = FALSE)
write.csv(data.frame(a = s$smkintensity82_71, sw = swc), "code/data/S12_cont.csv", row.names = FALSE)
