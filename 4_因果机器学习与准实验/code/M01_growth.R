# M01：经济增长收敛假说（CML 表 4.1）。数据 GrowthData 随 hdm 包提供：90 个国家，60 个控制变量
library(hdm); library(sandwich)
data(GrowthData)
Y <- GrowthData$Outcome; D <- GrowthData$gdpsh465
W <- as.matrix(GrowthData[, setdiff(names(GrowthData), c("Outcome", "intercept", "gdpsh465"))])
cat("n =", length(Y), " p =", ncol(W), "\n")
show <- function(name, b, se) cat(sprintf("%-28s %7.3f %6.3f  [%6.3f, %6.3f]\n", name, b, se, b - 1.96 * se, b + 1.96 * se))
hc <- function(fit, k, type = "HC1") sqrt(vcovHC(fit, type = type)[k, k])
# 1) 最小二乘：全部控制变量
ols <- lm(Y ~ D + W); show("OLS", coef(ols)[2], hc(ols, 2))
# 2) 双重 lasso：两次 lasso 取残差，再做一元回归
dl <- function(post) {
  ry <- rlasso(W, Y, post = post)$residuals; rd <- rlasso(W, D, post = post)$residuals
  lm(ry ~ rd)
}
f <- dl(FALSE); show("双重 lasso", coef(f)[2], hc(f, 2))
f2 <- dl(TRUE);  show("双重 lasso（Post-Lasso）", coef(f2)[2], hc(f2, 2))
# 3) 双重选择：两次选出的变量取并集
sy <- which(rlasso(W, Y)$index); sd_ <- which(rlasso(W, D)$index)
cat("预测 Y 选中：", colnames(W)[sy], "\n预测 D 选中：", colnames(W)[sd_], "\n")
u <- union(sy, sd_); ds <- lm(Y ~ D + W[, u]); show("双重选择", coef(ds)[2], hc(ds, 2))
# 4) 朴素的单重选择
s1 <- which(rlasso(cbind(D, W), Y)$index); cat("单重选择选中：", c("D", colnames(W))[s1], "\n")
nv <- if (length(setdiff(s1, 1))) lm(Y ~ D + W[, setdiff(s1, 1) - 1]) else lm(Y ~ D); show("单重选择（无效）", coef(nv)[2], hc(nv, 2))
# 5) 单因素回归
u0 <- lm(Y ~ D); show("不加控制变量", coef(u0)[2], hc(u0, 2))
# 供画图用的残差
ry <- rlasso(W, Y, post = FALSE)$residuals; rd <- rlasso(W, D, post = FALSE)$residuals
write.csv(data.frame(Y, D, ry = as.numeric(ry), rd = as.numeric(rd)), "code/data/M01_growth_resid.csv", row.names = FALSE)
