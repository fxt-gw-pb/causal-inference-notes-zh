# 第 10 章：复算书中的置信区间；条件性与维数灾难的模拟（在卷目录下运行：Rscript code/S10_random.R）
p <- 7/13; se <- sqrt(p * (1 - p) / 13); cat("Wald:", round(p + c(-1, 1) * 1.96 * se, 2), " se", round(se, 3), "\n")
v <- function(y, n) (y / n) * (1 - y / n) / n
ci <- function(e, V) round(e + c(-1, 1) * 1.96 * sqrt(V), 3)
cat("表 10.1 未调整：", 24/120 - 42/120, ci(24/120 - 42/120, v(24, 120) + v(42, 120)), "\n")
V1 <- v(4, 80) + v(2, 40); V0 <- v(20, 40) + v(40, 80)                                  # 技术要点 10.5：用观察人数
cat("表 10.2 调整：V1obs", signif(V1, 3), " V0obs", signif(V0, 3), " 区间", ci(0, V0 * V1 / (V0 + V1)), "\n")
cat("V1exp", signif((4/80) * (76/80) / 60 + (2/40) * (38/40) / 60, 3), "\n")
# 条件性：240 人随机分配（每组 120 人），L 的风险 .05 / .50，A 没有效应
set.seed(10); B <- 20000
sim <- t(replicate(B, {
  L <- rbinom(240, 1, .5); A <- sample(rep(0:1, 120)); Y <- rbinom(240, 1, ifelse(L == 1, .05, .5))
  d <- mean(L[A == 1]) - mean(L[A == 0]); un <- mean(Y[A == 1]) - mean(Y[A == 0])
  rl <- sapply(0:1, function(l) mean(Y[A == 1 & L == l]) - mean(Y[A == 0 & L == l])); c(d, un, sum(rl * c(mean(L == 0), mean(L == 1)))) }))
colnames(sim) <- c("d", "un", "adj")
cat("全部试验：均值", round(colMeans(sim), 4), " 标准差", round(apply(sim, 2, sd), 4), "\n")
k <- sim[, "d"] > .12; cat("失衡 > 0.12 的试验：", sum(k), " 平均失衡", round(mean(sim[k, 1]), 3), " 未调整", round(mean(sim[k, 2]), 3), " 调整", round(mean(sim[k, 3]), 4), "\n")
write.csv(round(sim[1:1500, ], 5), "code/S10_sim.csv", row.names = FALSE)
# 维数灾难：K 个二分类协变量（各 50%），240 人
curse <- t(sapply(0:12, function(K) rowMeans(replicate(400, {
  s <- if (K) as.integer(matrix(rbinom(240 * K, 1, .5), 240) %*% 2^(0:(K - 1))) else rep(0L, 240); A <- sample(rep(0:1, 120))
  n1 <- table(factor(s[A == 1], 0:(2^K - 1))); n0 <- table(factor(s[A == 0], 0:(2^K - 1))); ok <- n1 > 0 & n0 > 0
  w <- sum((n1 * n0 / (n1 + n0))[ok]); c(100 * sum((n1 + n0)[ok]) / 240, if (w > 0) 2 * 1.96 * sqrt(.275 * .725 / w) else NA) }), na.rm = TRUE)))
curse <- data.frame(K = 0:12, used = round(curse[, 1], 1), width = round(curse[, 2], 3)); print(curse)
write.csv(curse, "code/S10_curse.csv", row.names = FALSE)
# 情景 2：个体概率不同、个体固定时，p-hat 的方差小于二项方差
pi <- c(rep(.1, 6), rep(.9, 7)); cat("平均", mean(pi), " 二项方差", mean(pi) * (1 - mean(pi)) / 13, " 实际", mean(pi * (1 - pi)) / 13, "\n")
