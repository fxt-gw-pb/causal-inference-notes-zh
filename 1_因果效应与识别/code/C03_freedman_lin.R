# C03 补充图的模拟：Freedman（2008）的批评与 Lin（2013）的改进（在卷目录下运行：Rscript code/C03_freedman_lin.R）
# 固定一个 n = 200 的有限总体（科学表），只对处理分配做随机化，比较三种估计量的真实标准差：
#   不调整的均值差 tauhat、Fisher 的 ANCOVA（y ~ z + x）、Lin 的交互回归（y ~ z * x，x 已中心化）。
# 情形 A：两组斜率相同（Y(1) = 1 + X + e1，Y(0) = X + e0）；情形 B：斜率不同（Y(1) 斜率 1.5，Y(0) 斜率 -0.5）。
set.seed(2023); n <- 200; R <- 4000
x <- as.numeric(scale(rnorm(n), scale = FALSE)); e1 <- rnorm(n, sd = 0.6); e0 <- rnorm(n, sd = 0.6)
pop <- list(A = cbind(y1 = 1 + x + e1, y0 = x + e0), B = cbind(y1 = 1 + 1.5 * x + e1, y0 = -0.5 * x + e0))
X1 <- cbind(1, x)
fitcoef <- function(M, y) .lm.fit(M, y)$coefficients[2]
out <- NULL
for (sc in names(pop)) for (p in seq(0.1, 0.9, by = 0.05)) {
  n1 <- round(n * p); y1 <- pop[[sc]][, "y1"]; y0 <- pop[[sc]][, "y0"]; tau <- mean(y1 - y0)
  est <- replicate(R, { z <- sample(rep(c(1, 0), c(n1, n - n1))); y <- ifelse(z == 1, y1, y0)
    c(mean(y[z == 1]) - mean(y[z == 0]), fitcoef(cbind(1, z, x), y), fitcoef(cbind(1, z, x, z * x), y)) })
  out <- rbind(out, data.frame(scenario = sc, p = n1 / n, method = c("Neyman", "Fisher", "Lin"),
                               bias = rowMeans(est) - tau, sd = apply(est, 1, sd)))
}
write.csv(out, "code/data/C03_freedman_lin.csv", row.names = FALSE)
w <- reshape(out[, c("scenario", "p", "method", "sd")], idvar = c("scenario", "p"), timevar = "method", direction = "wide")
names(w) <- sub("sd.", "", names(w)); print(format(w[w$p %in% c(0.1, 0.2, 0.5, 0.8, 0.9), ], digits = 3), row.names = FALSE)
cat(sprintf("三种估计量偏倚的最大绝对值：%.4f（真实标准差约 0.05--0.2）\n", max(abs(out$bias))))
