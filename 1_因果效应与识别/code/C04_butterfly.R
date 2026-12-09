# C04 补充图：蝴蝶结构中调整与不调整 X 的偏倚（在卷目录下运行：Rscript code/C04_butterfly.R）
# 线性高斯模型，真实效应为 0：
#   U1, U2 独立 N(0,1)；X = s U1 + s U2 + eX；Z = s U1 + k X + eZ；Y = s U2 + k X + eY
# k = 0 时为 Ding 16.3.1 节的 M 结构（X 只是对撞因子）；k > 0 时 X 同时是混杂因素。
# s 为 M 结构四条边的系数（s = 1 即 Ding 的数值例子）。由协方差矩阵直接算出总体回归系数，再用模拟核对。
bias <- function(k, s) {
  A <- rbind(X = c(s, s, 1, 0, 0))                       # 列为 (U1, U2, eX, eZ, eY)，方差均为 1
  A <- rbind(A, Z = c(s, 0, 0, 1, 0) + k * A["X", ], Y = c(0, s, 0, 0, 1) + k * A["X", ])
  S <- A %*% t(A)
  c(k = k, s = s, unadj = S["Z", "Y"] / S["Z", "Z"],
    adj = unname(solve(S[c("Z", "X"), c("Z", "X")], S[c("Z", "X"), "Y"])[1]))
}
out <- as.data.frame(do.call(rbind, lapply(c(1, 0.5), function(s) t(sapply(seq(0, 0.6, by = 0.005), bias, s = s)))))
write.csv(out, "code/data/C04_butterfly.csv", row.names = FALSE)
print(round(out[out$k %in% c(0, 0.05, 0.1, 0.2, 0.4, 0.6), ], 3), row.names = FALSE)
for (s in c(1, 0.5)) {
  cross <- uniroot(function(k) abs(bias(k, s)["unadj"]) - abs(bias(k, s)["adj"]), c(1e-4, 0.5))$root
  cat(sprintf("s = %.1f：调整后偏倚恒为 %.3f；两者绝对值在 k = %.3f 处相等\n", s, bias(0, s)["adj"], cross)) }
set.seed(2023); n <- 1e5; U1 <- rnorm(n); U2 <- rnorm(n); X <- U1 + U2 + rnorm(n)
for (k in c(0, 0.2)) { Z <- U1 + k * X + rnorm(n); Y <- U2 + k * X + rnorm(n)
  cat(sprintf("模拟（s = 1，k = %.1f）：不调整 %.3f，调整 X %.3f\n", k, coef(lm(Y ~ Z))[2], coef(lm(Y ~ Z + X))[2])) }
