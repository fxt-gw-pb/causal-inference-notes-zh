# C11 复现：Ding 26.4.2 节 ARDS 死亡截断数据的存活者平均因果效应界与 Imbens-Manski 区间
# 数据只有表 26.1 的四格汇总（860 人）；在卷目录下运行：Rscript code/C11_ards_bounds.R
set.seed(26)
# 按表 26.1 还原个体数据：Z 处理，M 存活，Y 第 28 天能否自主呼吸（死亡者 Y 记 NA）
mk <- function(z, y1, y0, dead) data.frame(Z = z,
  M = c(rep(1, y1 + y0), rep(0, dead)), Y = c(rep(1, y1), rep(0, y0), rep(NA, dead)))
d <- rbind(mk(1, 54, 268, 109), mk(0, 59, 218, 152))
bounds <- function(d) {
  p11 <- mean(d$M[d$Z == 0]); p00 <- 1 - mean(d$M[d$Z == 1]); p10 <- 1 - p11 - p00
  e1 <- mean(d$Y[d$Z == 1 & d$M == 1]); e0 <- mean(d$Y[d$Z == 0 & d$M == 1])
  c(p11 = p11, p00 = p00, p10 = p10, e1 = e1, e0 = e0,
    l = ((p11 + p10) * e1 - p10) / p11 - e0, u = (p11 + p10) * e1 / p11 - e0)
}
est <- bounds(d)
boot <- replicate(2000, bounds(d[sample(nrow(d), replace = TRUE), ])[c("l", "u")])
se <- apply(boot, 1, sd); z <- qnorm(0.95)
im <- c(est["l"] - z * se["l"], est["u"] + z * se["u"])
cat(sprintf("人数 %d；pi(1,1) = %.3f，pi(0,0) = %.3f，pi(1,0) = %.3f\n", nrow(d), est["p11"], est["p00"], est["p10"]))
cat(sprintf("E(Y | Z=1, M=1) = 54/322 = %.3f；E(Y | Z=0, M=1) = 59/277 = %.3f\n", est["e1"], est["e0"]))
cat(sprintf("E{Y(1) | 1,1} 的界 [%.3f, %.3f]\n", est["l"] + est["e0"], est["u"] + est["e0"]))
cat(sprintf("tau(1,1) 的界 [%.3f, %.3f]；朴素比较（两组存活者）%.3f\n", est["l"], est["u"], est["e1"] - est["e0"]))
cat(sprintf("自助法 2000 次：se_l = %.3f，se_u = %.3f；Imbens-Manski 95%% 区间（z = 1.645） [%.3f, %.3f]\n",
            se["l"], se["u"], im[1], im[2]))
dir.create("code/data", showWarnings = FALSE)
write.csv(data.frame(p11 = est["p11"], p00 = est["p00"], p10 = est["p10"], naive = est["e1"] - est["e0"],
                     l = est["l"], u = est["u"], im_l = im[1], im_u = im[2]),
          "code/data/C11_ards.csv", row.names = FALSE)
