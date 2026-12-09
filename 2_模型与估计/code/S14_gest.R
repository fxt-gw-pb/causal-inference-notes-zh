# 第 14 章：程序 14.1–14.3 的最短复现（卷目录下运行）
source("../common/code/prep_nhefs.R"); suppressMessages(library(geepack))
L <- ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) +
       factor(exercise) + factor(active) + wt71 + I(wt71^2)
n <- nhefs
## 14.1 排序的两端；删失权重
o <- order(-n$wt82_71, na.last = NA); print(n[o[c(1, 2, length(o))], c("seqn", "wt82_71")])
pc <- fitted(glm(update(L, I(cens == 0) ~ qsmk + .), binomial, n)); n$wc <- 1/pc
d <- n[n$cens == 0, ]; cat("W^C 范围:", round(range(d$wc), 2), "\n")

## 14.2 网格搜索
one <- function(psi, dat = d) { dat$H <- dat$wt82_71 - psi * dat$qsmk
  m <- geeglm(update(L, qsmk ~ . + H), family = binomial, data = dat, weights = wc, id = seqn)
  coef(summary(m))["H", c("Estimate", "Std.err", "Pr(>|W|)")] }
options(warn = -1)
g <- seq(-2, 9, 0.1); R <- do.call(rbind, lapply(g, one)); names(R) <- c("a1", "se", "p"); R$psi <- g
print(round(one(3.446), 4)); print(subset(R, psi > 1.95 & psi < 5.05 & p > 0.05)[c(1, sum(R$p > 0.05 & R$psi > 1.95 & R$psi < 5.05)), ])
print(round(R[R$psi %in% c(3.4, 3.5), ], 5))
gg <- seq(2.3, 4.6, 0.01); pp <- sapply(gg, function(x) one(x)[[3]]); cat("95% CI:", range(gg[pp > 0.05]), "\n")
for (x in c(-20, 0, 10)) cat("psi =", x, unlist(round(one(x), 4)), "\n")
write.csv(R, "code/data/S14_grid.csv", row.names = FALSE)

## 14.3 闭式解
pa <- fitted(glm(update(L, qsmk ~ .), binomial, d, weights = wc))
r <- d$wc * (d$qsmk - pa)
cat("1 参数闭式解:", sum(r*d$wt82_71)/sum(r*d$qsmk), "\n")
gclosed <- function(x) { x$wc <- 1; NULL }
D <- cbind(1, d$smokeintensity); b <- solve(t(D * r * d$qsmk) %*% D, t(D) %*% (r*d$wt82_71)); cat("2 参数:", b, "\n")
cat("平均效应（2 参数）:", mean(cbind(1, n$smokeintensity) %*% b), "\n")
# 自助法
set.seed(14); B <- t(replicate(500, { x <- n[sample(nrow(n), replace = TRUE), ]
  x$wc <- 1/fitted(glm(update(L, I(cens == 0) ~ qsmk + .), binomial, x)); x <- x[x$cens == 0, ]
  p <- fitted(glm(update(L, qsmk ~ .), binomial, x, weights = wc)); r <- x$wc*(x$qsmk - p)
  D <- cbind(1, x$smokeintensity); c(sum(r*x$wt82_71)/sum(r*x$qsmk), solve(t(D*r*x$qsmk) %*% D, t(D) %*% (r*x$wt82_71))) }))
cat("自助法 SE:", round(apply(B, 2, sd), 3), "\n"); print(round(apply(B, 2, quantile, c(.025, .975)), 2))
# 敏感性分析（细节要点 14.2）：α1 取非零值时的 g 估计
f0 <- function(al) uniroot(function(x) one(x)[[1]] - al, c(-15, 25))$root
al <- c(-0.03, -0.02, -0.01, 0, 0.01, 0.02, 0.03); sa <- sapply(al, f0); print(round(rbind(al, sa), 2)); cat("H 的标准差:", sd(d$wt82_71 - 3.446*d$qsmk), "\n")
# 三个候选值：H 与 A 的关系（按残差化后的均值看）
res <- function(psi) { H <- d$wt82_71 - psi*d$qsmk; m <- lm(update(L, H ~ .), cbind(d, H)); tapply(resid(m), d$qsmk, mean) }
print(sapply(c(-20, 0, 3.446, 10), res))
write.csv(data.frame(qsmk = d$qsmk, Y = d$wt82_71), "code/data/S14_y.csv", row.names = FALSE)
