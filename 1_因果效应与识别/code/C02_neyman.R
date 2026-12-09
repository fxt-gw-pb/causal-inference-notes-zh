# C02 复现：Ding 4.4--4.5 节（在卷目录下运行：Rscript code/C02_neyman.R）
# 1) LaLonde 试验数据：定理 4.1 的估计与 OLS、EHW 各型标准误
# 2) 4.5.1 节的模拟：三种潜在结局相关结构下的真实方差、估计方差与覆盖率
suppressMessages({ library(Matching); library(car) }); data(lalonde)
z <- lalonde$treat; y <- lalonde$re78; n1 <- sum(z); n0 <- length(z) - n1; n <- n1 + n0
tauhat <- mean(y[z == 1]) - mean(y[z == 0]); vhat <- var(y[z == 1]) / n1 + var(y[z == 0]) / n0
olsfit <- lm(y ~ z)
se <- c(Neyman = sqrt(vhat), OLS = summary(olsfit)$coef[2, 2],
        sapply(c(hc0 = "hc0", hc1 = "hc1", hc2 = "hc2", hc3 = "hc3"), function(t) sqrt(hccm(olsfit, type = t)[2, 2])))
cat("== LaLonde：tauhat =", round(tauhat, 3), "\n"); print(round(se, 4))
S1 <- var(y[z == 1]); S0 <- var(y[z == 0])
cat(sprintf("式 (4.4) 的近似 S1/n0 + S0/n1 开方 = %.1f；Neyman 的 S1/n1 + S0/n0 开方 = %.1f\n", sqrt(S1 / n0 + S0 / n1), sqrt(vhat)))
h <- hatvalues(olsfit); cat("杠杆值：处理组", unique(round(h[z == 1], 6)), "= 1/n1 =", round(1 / n1, 6),
                            "；对照组", unique(round(h[z == 0], 6)), "= 1/n0 =", round(1 / n0, 6), "\n")

cat("\n== 4.5.1 节模拟（n = 100，n1 = 60，10^4 次）\n")
set.seed(2023); n <- 100; n1 <- 60; n0 <- 40; MC <- 10^4
y0 <- sort(rexp(n), decreasing = TRUE)
y1 <- y0 + 1                                   # 与原书相同：y1 固定，只重排 y0
sims <- list(constant = y0, negative = sort(y0), independent = sample(y0))
res <- sapply(sims, function(y0) {
  tau <- mean(y1 - y0)
  r <- replicate(MC, { z <- sample(c(rep(1, n1), rep(0, n0)))
    th <- mean(y1[z == 1]) - mean(y0[z == 0]); v <- var(y1[z == 1]) / n1 + var(y0[z == 0]) / n0
    c(th, v, abs(th - tau) <= qnorm(0.975) * sqrt(v)) })
  c(var = var(r[1, ]), `estimated var` = mean(r[2, ]), `coverage rate` = mean(r[3, ])) })
print(round(res, 3))
