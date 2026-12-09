# M01：CML 例 4.3.1 的模拟，比较单重选择、双重 lasso、双重选择、去偏 lasso（真值 alpha = 1）
library(hdm); library(parallel)
RNGkind("L'Ecuyer-CMRG"); set.seed(1207)
n <- p <- 100; B <- 2000; g <- b <- 1 / (1:p)^2
se1 <- function(fit, k) sqrt(sandwich::vcovHC(fit, type = "HC1")[k, k])
one <- function(i) {
  W <- matrix(rnorm(n * p), n, p); D <- drop(W %*% g) + rnorm(n) / 4; Y <- D + drop(W %*% b) + rnorm(n)
  lYDW <- rlasso(cbind(D, W), Y); sel <- setdiff(which(lYDW$index), 1) - 1        # 单重选择
  f1 <- if (length(sel)) lm(Y ~ D + W[, sel]) else lm(Y ~ D)
  lY <- rlasso(W, Y); lD <- rlasso(W, D)
  ry <- as.numeric(lY$residuals); rd <- as.numeric(lD$residuals); f2 <- lm(ry ~ rd)  # 双重 lasso
  u <- union(which(lY$index), which(lD$index)); f3 <- if (length(u)) lm(Y ~ D + W[, u]) else lm(Y ~ D)   # 双重选择
  bh <- lYDW$beta[-1]; r <- Y - lYDW$intercept - drop(W %*% bh); r <- as.numeric(r)
  a4 <- mean(rd * r) / mean(rd * D); e4 <- r - a4 * D                              # 去偏 lasso
  s4 <- sqrt(mean(rd^2 * e4^2) / mean(rd * D)^2 / n)
  orc <- lm(I(Y - drop(W %*% (g + b))) ~ 0 + I(D - drop(W %*% g)))  # 已知总体残差
  c(单重选择 = coef(f1)[[2]], 双重lasso = coef(f2)[[2]], 双重选择 = coef(f3)[[2]], 去偏lasso = a4, 已知总体残差 = coef(orc)[[1]],
    se单重选择 = se1(f1, 2), se双重lasso = se1(f2, 2), se双重选择 = se1(f3, 2), se去偏lasso = s4, se已知总体残差 = se1(orc, 1),
    nsel = length(sel), nu = length(u))
}
R <- do.call(rbind, mclapply(1:B, one, mc.cores = as.integer(Sys.getenv("JOBS", "4"))))
est <- R[, 1:5]; se <- R[, 6:10]
tab <- data.frame(偏倚 = colMeans(est) - 1, 标准差 = apply(est, 2, sd), 平均标准误 = colMeans(se),
                  覆盖率 = colMeans(abs(est - 1) <= 1.96 * se))
print(round(tab, 3)); cat("单重选择平均选中", mean(R[, "nsel"]), "个；并集平均", mean(R[, "nu"]), "个\n")
write.csv(R, "code/data/M01_sim.csv", row.names = FALSE)
