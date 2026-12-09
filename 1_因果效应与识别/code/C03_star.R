# C03 复现：Ding 6.4 节 Angrist 等（2009）STAR 数据（在卷目录下运行：Rscript code/C03_star.R）
# 数据为 Ding 在 Harvard Dataverse 公开的 star.dta（doi:10.7910/DVN/ZX3VEV，file id 7440219），运行时下载。
suppressMessages({ library(foreign); library(car) })
p <- file.path(tempdir(), "star.dta")
if (!file.exists(p)) download.file("https://dataverse.harvard.edu/api/access/datafile/7440219?format=original", p, quiet = TRUE, mode = "wb")
angrist <- read.dta(p)
cat("全部学生", nrow(angrist), "人；对照组", sum(angrist$control), "人，sfsp 组", sum(angrist$sfsp), "人，另两组",
    sum(angrist$ssp) + sum(angrist$sfp), "人\n")
est <- function(d) {
  y <- d$GPA_year1; y <- ifelse(is.na(y), mean(y, na.rm = TRUE), y); z <- d$sfsp
  x <- scale(as.matrix(d[, c("female", "gpa0")]))
  f0 <- lm(y ~ z); fF <- lm(y ~ z + x); fL <- lm(y ~ z * x)
  se <- function(f) sqrt(hccm(f, type = "hc2")[2, 2])
  res <- rbind(Neyman = c(coef(f0)[2], se(f0)), Fisher_ANCOVA = c(coef(fF)[2], se(fF)), Lin = c(coef(fL)[2], se(fL)))
  res <- cbind(res, res[, 1] / res[, 2], 2 * pnorm(-abs(res[, 1] / res[, 2])))
  dimnames(res) <- list(rownames(res), c("estimate", "s.e.", "t-stat", "p-value")); round(res, 3) }
# 原书写 subset(angrist, control == 1||sfsp == 1)。旧版 R 的 || 只看第一个元素（第一名学生 control = 1），
# 结果为一个 TRUE，subset 保留了全部学生；R 4.3 起这样写会报错。下面分别按原书实际用到的数据与正文本意计算。
cat("\n== 原书实际用到的数据（全部学生，另两组也算作对照）\n"); print(est(angrist))
cat("\n== 按正文本意：只取对照组与 sfsp 组\n"); a2 <- subset(angrist, control == 1 | sfsp == 1); print(est(a2))

cat("\n== 命题 6.2 与式 (6.12) 的数值验证（对照组与 sfsp 组）\n")
y <- a2$GPA_year1; y <- ifelse(is.na(y), mean(y, na.rm = TRUE), y); z <- a2$sfsp
x <- scale(as.matrix(a2[, c("female", "gpa0")]), scale = FALSE)          # 只中心化
n1 <- sum(z); n0 <- sum(1 - z); n <- n1 + n0
g1 <- coef(lm(y[z == 1] ~ x[z == 1, ])); g0 <- coef(lm(y[z == 0] ~ x[z == 0, ]))
tauL <- coef(lm(y ~ z * x))[2]
tauhat <- mean(y[z == 1]) - mean(y[z == 0]); tauX <- colMeans(x[z == 1, ]) - colMeans(x[z == 0, ])
gam <- n0 / n * g1[-1] + n1 / n * g0[-1]
cat(sprintf("交互回归中 z 的系数 %.6f；两组分别回归的截距差 %.6f；tauhat - gamma' tauX = %.6f\n",
            tauL, g1[1] - g0[1], tauhat - sum(gam * tauX)))
xr <- as.matrix(a2[, c("female", "gpa0")])
cat(sprintf("协变量不中心化时，交互回归中 z 的系数 %.6f（是 female = 0、gpa0 = 0 处的效应，不是平均效应）\n", coef(lm(y ~ z * xr))[2]))
