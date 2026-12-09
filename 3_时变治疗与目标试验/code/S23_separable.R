# S23：可分效应、中介公式与三臂试验（在卷目录下运行：Rscript code/S23_separable.R）
# 吸烟 A 拆成尼古丁 N 与其他成分 O；中介 M 为 6 个月时的高血压，结局 Y 为 1 年内心肌梗死。
# 先为每个人生成全部反事实（N, O 取 0/1，M 取 0/1），再分别“做”两个试验：
#   试验 1（两臂）：A 随机，N = O = A，用观测数据算中介公式 sum_m E[Y | A=1, m] Pr(m | A=0)；
#   试验 2（三臂）：(N, O) = (0,0)、(1,1)、(0,1) 随机各 1/3，第三臂是无尼古丁香烟。
set.seed(23); n <- 600000
scen <- list(
  "1 故事成立" = list(pM = function(nn, o, U) 0.2 + 0.3 * nn,
                      pY = function(nn, o, m, U) 0.05 + 0.15 * o + 0.25 * m),
  "2 U 仅在 (0,1) 下起作用" = list(pM = function(nn, o, U) 0.2 + 0.3 * nn + (0.4 * U - 0.1) * (1 - nn),
                      pY = function(nn, o, m, U) 0.05 + 0.15 * o + 0.1 * m + 0.4 * m * U * o),
  "3 O -> M" = list(pM = function(nn, o, U) 0.2 + 0.3 * nn + 0.2 * o,
                      pY = function(nn, o, m, U) 0.05 + 0.15 * o + 0.25 * m),
  "4 N -> Y" = list(pM = function(nn, o, U) 0.2 + 0.3 * nn,
                      pY = function(nn, o, m, U) 0.05 + 0.15 * o + 0.25 * m + 0.1 * nn)
)
run <- function(s) {
  U <- rbinom(n, 1, 0.5); uM <- runif(n); uY <- runif(n)
  Mcf <- function(nn, o) as.integer(uM < s$pM(nn, o, U))            # M^{n,o}
  Ycf <- function(nn, o, m) as.integer(uY < s$pY(nn, o, m, U))      # Y^{n,o,m}
  Yfull <- function(nn, o, m = Mcf(nn, o)) Ycf(nn, o, m)             # Y^{n,o} = Y^{n,o,M^{n,o}}
  truth_cross <- mean(Yfull(1, 1, Mcf(0, 0)))                         # E[Y^{a=1, M^{a=0}}]
  truth_sep <- mean(Yfull(0, 1))                                      # E[Y^{n=0, o=1}]
  # 试验 1：两臂
  A <- rbinom(n, 1, 0.5); M <- ifelse(A == 1, Mcf(1, 1), Mcf(0, 0)); Y <- ifelse(A == 1, Ycf(1, 1, M), Ycf(0, 0, M))
  medf <- sum(sapply(0:1, function(m) mean(Y[A == 1 & M == m]) * mean(M[A == 0] == m)))
  # 试验 2：三臂
  arm <- sample(1:3, n, replace = TRUE); N <- c(0, 1, 0)[arm]; O <- c(0, 1, 1)[arm]
  M2 <- ifelse(arm == 1, Mcf(0, 0), ifelse(arm == 2, Mcf(1, 1), Mcf(0, 1)))
  Y2 <- ifelse(arm == 1, Ycf(0, 0, M2), ifelse(arm == 2, Ycf(1, 1, M2), Ycf(0, 1, M2)))
  chk_ii <- mean(M2[arm == 3]) - mean(M2[arm == 1])                   # E[M|N=0,O=1] - E[M|N=0,O=0]
  chk_i <- max(sapply(0:1, function(m) abs(mean(Y2[arm == 2 & M2 == m]) - mean(Y2[arm == 3 & M2 == m]))))
  c(中介公式 = medf, 三臂试验第三臂 = mean(Y2[arm == 3]), 跨世界真值 = truth_cross,
    `E[Y^(n=0,o=1)]` = truth_sep, 检验ii = chk_ii, 检验i或iii = chk_i,
    `E[Y^(a=0)]` = mean(Yfull(0, 0)), `E[Y^(a=1)]` = mean(Yfull(1, 1)))
}
res <- t(sapply(scen, run))
cat("检验ii = E[M | N=0, O=1] - E[M | N=0, O=0]；检验i或iii = max_m |E[Y | N=1, O=1, m] - E[Y | N=0, O=1, m]|\n")
out <- res[, c(1, 2, 3, 5, 6)]; colnames(out) <- c("中介公式", "第三臂", "跨世界量", "检验ii", "检验i/iii")
print(round(out, 3))
cat("\n总效应的分解（情形 1）：\n")
r1 <- res[1, ]
cat(sprintf("  E[Y^(a=0)] = %.3f，E[Y^(n=0,o=1)] = %.3f，E[Y^(a=1)] = %.3f\n", r1["E[Y^(a=0)]"], r1["E[Y^(n=0,o=1)]"], r1["E[Y^(a=1)]"]))
cat(sprintf("  O 的可分效应（= 纯直接效应）%.3f；N 的可分效应（= 总间接效应）%.3f；总效应 %.3f\n",
            r1["E[Y^(n=0,o=1)]"] - r1["E[Y^(a=0)]"], r1["E[Y^(a=1)]"] - r1["E[Y^(n=0,o=1)]"], r1["E[Y^(a=1)]"] - r1["E[Y^(a=0)]"]))
dir.create("code/data", showWarnings = FALSE)
write.csv(data.frame(scenario = rownames(res), res, check.names = FALSE), "code/data/S23_separable.csv", row.names = FALSE)
