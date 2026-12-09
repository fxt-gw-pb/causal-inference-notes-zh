# M01：CPS 2015 工资差距的异质性（CML 表 4.2、4.3）。数据来自原书公开仓库 wage2015_subsample_inference.csv
# 一个接一个的双重 lasso：12 个目标系数各做一次；约 1000 个控制变量，并行
library(hdm); library(parallel)
d <- read.csv("../src/ext/CML_nb/wage2015_subsample_inference.csv")
mods <- c("shs","hsg","scl","clg","mw","so","we","exp1","exp2","exp3","exp4")
for (m in mods) d[[m]] <- d[[m]] - mean(d[[m]])                                     # 效应修饰因素先减去样本均值
X <- model.matrix(as.formula(paste("~ 0 + (", paste(c(mods[1:4], "factor(occ2)", "factor(ind2)", mods[5:11]), collapse = "+"),
       ")^2 + sex + sex:(", paste(mods, collapse = "+"), ")")), d)
X <- X[, apply(X, 2, var) > 0]; tg <- grep("sex", colnames(X)); y <- d$lwage
cat("n =", nrow(X), " 控制变量 =", ncol(X) - length(tg), " 目标系数 =", length(tg), "\n")
print(colnames(X)[tg])
n <- nrow(X)
t0 <- Sys.time()
res <- mclapply(tg, function(l) {
  ry <- as.numeric(rlasso(X[, -l], y, post = FALSE)$residuals); rd <- as.numeric(rlasso(X[, -l], X[, l], post = FALSE)$residuals)
  a <- sum(ry * rd) / sum(rd^2); e <- ry - mean(ry) - a * (rd - mean(rd)); list(a = a, psi = rd * e / mean(rd^2))
}, mc.cores = as.integer(Sys.getenv("JOBS", "4")))
print(Sys.time() - t0)
a <- sapply(res, `[[`, "a"); P <- sapply(res, `[[`, "psi"); V <- crossprod(P) / n; se <- sqrt(diag(V) / n)
set.seed(1); Z <- MASS::mvrnorm(1e5, rep(0, length(a)), cov2cor(V)); cc <- quantile(apply(abs(Z), 1, max), .95)
out <- data.frame(term = colnames(X)[tg], est = a, se = se, p = 2 * pnorm(-abs(a / se)), lo = a - 1.96 * se, hi = a + 1.96 * se,
                  jlo = a - cc * se, jhi = a + cc * se)
cat("同时置信带临界值 c =", round(cc, 3), "；Bonferroni", round(qnorm(1 - .025 / length(a)), 3), "\n")
print(cbind(out[1], round(out[-1], 3))); write.csv(out, "code/data/M01_wage.csv", row.names = FALSE)
