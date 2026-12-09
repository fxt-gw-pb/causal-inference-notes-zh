# M01：偏倚随样本量的变化（p = n），以及三个 lasso 各自选中前几个控制变量的频率（n = 100）
library(hdm); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(2412)
one <- function(n) {
  p <- n; g <- b <- 1 / (1:p)^2
  W <- matrix(rnorm(n * p), n, p); D <- drop(W %*% g) + rnorm(n) / 4; Y <- D + drop(W %*% b) + rnorm(n)
  l1 <- rlasso(cbind(D, W), Y); s1 <- l1$index[-1]; lY <- rlasso(W, Y); lD <- rlasso(W, D)
  f1 <- if (any(s1)) lm.fit(cbind(1, D, W[, s1]), Y)$coefficients[2] else lm.fit(cbind(1, D), Y)$coefficients[2]
  ry <- as.numeric(lY$residuals); rd <- as.numeric(lD$residuals)
  c(naive = f1[[1]], dl = sum(ry * rd) / sum(rd^2), s1 = s1[1:6] * 1, sY = lY$index[1:6] * 1, sD = lD$index[1:6] * 1)
}
ns <- c(100, 200, 400, 800); B <- 600
out <- lapply(ns, function(n) do.call(rbind, mclapply(1:B, function(i) one(n), mc.cores = as.integer(Sys.getenv("JOBS", "4")))))
tab <- do.call(rbind, Map(function(n, m) data.frame(n = n, method = c("naive", "dl"), bias = colMeans(m[, 1:2]) - 1,
        sd = apply(m[, 1:2], 2, sd)), ns, out))
tab$rnbias <- sqrt(tab$n) * tab$bias; tab$ratio <- tab$bias / tab$sd; print(tab, digits = 3)
write.csv(tab, "code/data/M01_sim_n.csv", row.names = FALSE)
sel <- matrix(colMeans(out[[1]][, -(1:2)]), 6, 3, dimnames = list(paste0("W", 1:6), c("Y~D+W", "Y~W", "D~W")))
print(round(sel, 2)); write.csv(sel, "code/data/M01_sel.csv")
