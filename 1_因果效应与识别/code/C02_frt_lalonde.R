# C02 复现：Ding 3.4 节 LaLonde 试验数据的 FRT（在卷目录下运行：Rscript code/C02_frt_lalonde.R）
# 数据来自 Matching 包（445 人：处理组 185，对照组 260）。蒙特卡罗次数与原书相同（10^4），
# 原书未设随机数种子，这里设 set.seed(2023)，P 值的第三位小数可能与原书不同。
suppressMessages(library(Matching)); data(lalonde)
z <- lalonde$treat; y <- lalonde$re78
n1 <- sum(z); n0 <- sum(1 - z); n <- n1 + n0
stat <- function(zz) c(tauhat = unname(t.test(y[zz == 1], y[zz == 0], var.equal = TRUE)$statistic),
                       student = unname(t.test(y[zz == 1], y[zz == 0], var.equal = FALSE)$statistic),
                       W = unname(suppressWarnings(wilcox.test(y[zz == 1], y[zz == 0]))$statistic),
                       D = unname(suppressWarnings(ks.test(y[zz == 1], y[zz == 0]))$statistic),
                       diff = mean(y[zz == 1]) - mean(y[zz == 0]))
obs <- stat(z)
cat("== 检验统计量的观测值\n"); print(signif(obs[1:4], 7))
set.seed(2023); MC <- 10^4
perm <- t(replicate(MC, stat(sample(z))))
exact.pv <- colMeans(sweep(perm[, 1:4], 2, obs[1:4], ">="))
asym.pv <- c(t.test(y[z == 1], y[z == 0], var.equal = TRUE)$p.value,
             t.test(y[z == 1], y[z == 0], var.equal = FALSE)$p.value,
             suppressWarnings(wilcox.test(y[z == 1], y[z == 0]))$p.value,
             suppressWarnings(ks.test(y[z == 1], y[z == 0]))$p.value)
cat("\n== FRT 单侧 P 值（原书 0.002 0.002 0.006 0.040）\n"); print(round(exact.pv, 3))
cat("== 渐近 P 值（原书 0.005 0.008 0.011 0.046）\n"); print(round(asym.pv, 3))
cat("== 前三个 FRT P 值乘以 2 后\n"); print(round(2 * exact.pv[1:3], 3))
cat("\n== 均值差 tauhat 与两种方差\n")
s2 <- var(y); S1 <- var(y[z == 1]); S0 <- var(y[z == 0])
cat(sprintf("均值差 %.1f 美元；FRT 原假设下的标准差 sqrt(n s^2/(n1 n0)) = %.1f；Neyman 标准误 sqrt(S1^2/n1 + S0^2/n0) = %.1f\n",
            obs["diff"], sqrt(n * s2 / (n1 * n0)), sqrt(S1 / n1 + S0 / n0)))
cat(sprintf("置换分布中均值差的标准差 %.1f；FRT 单侧 P 值（以均值差为统计量）%.4f\n",
            sd(perm[, "diff"]), mean(perm[, "diff"] >= obs["diff"])))
set.seed(1); d2 <- replicate(2e5, { zz <- sample(z); mean(y[zz == 1]) - mean(y[zz == 0]) })
cat(sprintf("改用 2e5 次置换：标准差 %.1f，单侧 P 值 %.4f（上面的 10^4 次含蒙特卡罗误差）\n", sd(d2), mean(d2 >= obs["diff"])))
write.csv(data.frame(diff = perm[, "diff"]), "code/data/C02_perm_diff.csv", row.names = FALSE)
write.csv(data.frame(obs = obs["diff"], sd_frt = sqrt(n * s2 / (n1 * n0)), se_neyman = sqrt(S1 / n1 + S0 / n0)),
          "code/data/C02_lalonde_summary.csv", row.names = FALSE)
