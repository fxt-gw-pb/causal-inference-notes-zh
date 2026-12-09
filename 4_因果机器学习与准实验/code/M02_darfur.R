# M02：达尔富尔调查的敏感性分析（CML 例 12.2.2）。数据：原书公开仓库 darfur.csv
d <- read.csv("../src/ext/CML_nb/darfur.csv"); ctl <- c("female", "age", "farmer_dar", "herder_dar", "pastvoted", "hhsize_darfur")
r <- function(v) resid(lm(d[[v]] ~ factor(d$village)))            # 先剔除村庄
Y <- r("peacefactor"); D <- r("directlyharmed"); X <- sapply(ctl, r)
ry <- resid(lm(Y ~ X)); rd <- resid(lm(D ~ X)); f <- lm(ry ~ rd); b <- coef(f)[[2]]
R2D <- summary(lm(D ~ X))$r.squared
R2Y <- summary(lm(resid(lm(Y ~ D)) ~ apply(X, 2, function(x) resid(lm(x ~ D)))))$r.squared
vY <- mean(resid(f)^2); vD <- mean(rd^2)
bias <- function(ry2, rd2) sqrt(ry2 * rd2 / (1 - rd2) * vY / vD)
cat(sprintf("n=%d beta=%.4f  R2_Y=%.3f R2_D=%.3f  E[(Y-bD)^2]=%.4f E[D^2]=%.4f\n", nrow(d), b, R2Y, R2D, vY, vD))
cat(sprintf("基准偏倚（0.13, 0.01）= %.4f；下界 %.4f\n", bias(.13, .01), b - bias(.13, .01)))
# 稳健值：两个偏 R2 同为多少时，偏倚等于 beta（使下界为 0）
rv <- uniroot(function(u) bias(u, u) - b, c(.001, .9))$root; cat(sprintf("使下界为 0 的相同偏 R2 = %.3f\n", rv))
g <- seq(.001, .4, .001); write.csv(data.frame(rd2 = g, base = .0236^2 * (1 - g) / g * vD / vY, zero = b^2 * (1 - g) / g * vD / vY), "code/data/M02_darfur.csv", row.names = FALSE)
# 各已测协变量单独的偏 R2，作为比较的尺度
for (k in seq_along(ctl)) { Z <- X[, -k]; pd <- summary(lm(resid(lm(D ~ Z)) ~ resid(lm(X[, k] ~ Z))))$r.squared
  py <- summary(lm(resid(lm(Y ~ D + Z)) ~ resid(lm(X[, k] ~ D + Z))))$r.squared; cat(sprintf("%-14s R2_D=%.4f R2_Y=%.4f\n", ctl[k], pd, py)) }
