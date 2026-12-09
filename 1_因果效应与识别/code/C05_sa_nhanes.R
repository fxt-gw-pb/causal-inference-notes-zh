# C05 复现：Ding 18.3.2 节表 18.2（在卷目录下运行：Rscript code/C05_sa_nhanes.R）
# nhanes_bmi.csv 为 Ding 在 Harvard Dataverse 公开的数据（doi:10.7910/DVN/ZX3VEV，file id 7440222），运行时下载。
dd <- Sys.getenv("DING_DATA", tempdir())
p <- file.path(dd, "nhanes_bmi.csv")
if (!file.exists(p)) download.file("https://dataverse.harvard.edu/api/access/datafile/7440222?format=original", p, quiet = TRUE, mode = "wb")
OS_est_sa <- function(z, y, x, out.family = gaussian, truncps = c(0, 1), e1 = 1, e0 = 1) {
  pscore <- glm(z ~ x, family = binomial)$fitted.values
  pscore <- pmax(truncps[1], pmin(truncps[2], pscore))
  outcome1 <- glm(y ~ x, weights = z, family = out.family)$fitted.values
  outcome0 <- glm(y ~ x, weights = (1 - z), family = out.family)$fitted.values
  ace.reg <- mean(z * y) + mean((1 - z) * outcome1 / e1) - mean(z * outcome0 * e0) - mean((1 - z) * y)
  w1 <- pscore + (1 - pscore) / e1
  w0 <- pscore * e0 + (1 - pscore)
  ace.ipw0 <- mean(z * y * w1 / pscore) - mean((1 - z) * y * w0 / (1 - pscore))
  ace.ipw <- mean(z * y * w1 / pscore) / mean(z / pscore) - mean((1 - z) * y * w0 / (1 - pscore)) / mean((1 - z) / (1 - pscore))
  aug <- outcome1 / pscore / e1 + outcome0 * e0 / (1 - pscore)
  ace.dr <- ace.ipw0 + mean((z - pscore) * aug)        # 原书代码（符号与式上方的公式相反）
  ace.dr.fix <- ace.ipw0 - mean((z - pscore) * aug)    # 按 Ding 18.3.1 节双重稳健公式
  c(ace.reg, ace.ipw0, ace.ipw, ace.dr, ace.dr.fix)
}
nhanes_bmi <- read.csv(p)[, -1]
z <- nhanes_bmi$School_meal; y <- nhanes_bmi$BMI
x <- scale(as.matrix(nhanes_bmi[, -c(1, 2)]))
cat("样本量", length(z), "；参加学校供餐", sum(z), "人；平均 BMI", round(mean(y), 2), "\n")
E1 <- E0 <- c(1/2, 1/1.7, 1/1.5, 1/1.3, 1, 1.3, 1.5, 1.7, 2)
EST <- outer(E1, E0)
for (i in seq_along(E1)) for (j in seq_along(E0)) EST[i, j] <- OS_est_sa(z, y, x, e1 = E1[i], e0 = E0[j])[4]
lab <- c("1/2", "1/1.7", "1/1.5", "1/1.3", "1", "1.3", "1.5", "1.7", "2")
dimnames(EST) <- list(e1 = lab, e0 = lab)
cat("\n表 18.2（双重稳健估计；行 e1，列 e0）\n"); print(round(EST, 2))
cat("\ne1 = e0 = 1 时：回归、IPW、Hajek IPW、双重稳健（原书代码）、双重稳健（按公式）\n"); print(round(OS_est_sa(z, y, x), 3))
cat("对照 Ding 12.3.3 节：reg -0.017，HT -1.516，Hajek -0.156，DR -0.019\n")
FIX <- REG <- EST
for (i in seq_along(E1)) for (j in seq_along(E0)) { r <- OS_est_sa(z, y, x, e1 = E1[i], e0 = E0[j]); FIX[i, j] <- r[5]; REG[i, j] <- r[1] }
cat("\n改正符号后的双重稳健估计（行 e1，列 e0）\n"); print(round(FIX, 2))
cat("\n结局回归估计（行 e1，列 e0）\n"); print(round(REG, 2))
write.csv(data.frame(e1 = rep(E1, 9), e0 = rep(E0, each = 9), book = as.vector(EST), dr_fixed = as.vector(FIX), reg = as.vector(REG)),
          "code/data/C05_table18_2.csv", row.names = FALSE)
# 补充：BMI 均值约 20，比值参数偏离 1 的 5% 约相当于 BMI 差 1；看这一较小范围内改正后的双重稳健估计
cat("\n较小范围（改正符号后）：\n")
for (e in list(c(1.05, 1.05), c(1/1.05, 1/1.05), c(1.05, 1/1.05), c(1/1.05, 1.05)))
  cat(sprintf("e1 = %.3f, e0 = %.3f：%.2f\n", e[1], e[2], OS_est_sa(z, y, x, e1 = e[1], e0 = e[2])[5]))
