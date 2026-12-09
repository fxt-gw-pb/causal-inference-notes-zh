# C09：孟德尔随机化。在卷目录下运行：Rscript code/C09_mr.R
# 数据：mr.raps 包的 bmi.sbp（公开的 GWAS 汇总数据，160 个 SNP；暴露 BMI，结局收缩压）
suppressMessages(library(MendelianRandomization))
f <- "code/data/C09_bmisbp.csv"
if (!file.exists(f)) {
  load("../src/ext/C09/data/bmi.sbp.rda")
  write.csv(bmi.sbp[, c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome","pval.selection")], f, row.names = FALSE)
}
d <- read.csv(f)
## 1. Ding 25.3 的结果
fisher.weight <- function(est, se) c(est = sum(est/se^2)/sum(1/se^2), se = sqrt(1/sum(1/se^2)))
iv <- with(d, beta.outcome/beta.exposure)
print(fisher.weight(iv, with(d, se.outcome/beta.exposure)))
print(fisher.weight(iv, with(d, sqrt(se.outcome^2 + iv^2*se.exposure^2)/beta.exposure)))
m1 <- lm(beta.outcome ~ 0 + beta.exposure, d, weights = 1/se.outcome^2)
m0 <- lm(beta.outcome ~ beta.exposure, d, weights = 1/se.outcome^2)
print(summary(m1)$coef); print(summary(m0)$coef); cat("残差标准误", summary(m1)$sigma, "\n")
## 2. 异质性与工具强度
Q <- sum(resid(m1)^2/d$se.outcome^2); df <- nrow(d) - 1
cat("Q =", Q, " df =", df, " I2 =", 1 - df/Q, " 平均 F =", mean((d$beta.exposure/d$se.exposure)^2), "\n")
## 3. 先统一方向（BMI 关联为正）再做 Egger
o <- within(d, {s <- sign(beta.exposure); beta.exposure <- s*beta.exposure; beta.outcome <- s*beta.outcome})
print(summary(lm(beta.outcome ~ beta.exposure, o, weights = 1/se.outcome^2))$coef)
## 4. MendelianRandomization 包
x <- mr_input(bx = o$beta.exposure, bxse = o$se.exposure, by = o$beta.outcome, byse = o$se.outcome, snps = o$SNP,
              exposure = "BMI", outcome = "SBP")
a <- mr_ivw(x, model = "random"); b <- mr_ivw(x, model = "fixed"); e <- mr_egger(x); set.seed(1); w <- mr_median(x, weighting = "weighted")
set.seed(1); mo <- tryCatch(mr_mbe(x, iterations = 2000), error = function(e) NULL)
cm <- tryCatch(mr_conmix(x), error = function(e) NULL)
row <- function(n, z, lo, hi) data.frame(method = n, est = z, lo = lo, hi = hi)
R <- rbind(row("IVW（固定效应）", b$Estimate, b$CILower, b$CIUpper), row("IVW（乘法随机效应）", a$Estimate, a$CILower, a$CIUpper),
           row("MR-Egger", e$Estimate, e$CILower.Est, e$CIUpper.Est), row("加权中位数", w$Estimate, w$CILower, w$CIUpper))
if (!is.null(mo)) R <- rbind(R, row("众数法", mo$Estimate, mo$CILower, mo$CIUpper))
if (!is.null(cm)) print(cm)
## MR-RAPS（正文 Zhao 等 2020 的简化版：轮廓得分，允许多效性方差 tau2）
ll <- function(p) { v <- d$se.outcome^2 + p[1]^2*d$se.exposure^2 + exp(p[2]); sum((d$beta.outcome - p[1]*d$beta.exposure)^2/v + log(v)) }
op <- optim(c(.3, -8), ll); cat("APS（允许多效性）beta =", op$par[1], " tau =", exp(op$par[2]/2), "\n")
print(R); print(e)
write.csv(R, "code/data/C09_methods.csv", row.names = FALSE)
## 5. 逐个剔除
l <- sapply(seq_len(nrow(d)), function(i) coef(lm(beta.outcome ~ 0 + beta.exposure, d[-i, ], weights = 1/se.outcome^2)))
cat("逐个剔除的范围", range(l), " 最有影响：", d$SNP[which.max(abs(l - coef(m1)))], "\n")
## 6. 模拟：三种多效性（真实效应 0.3，40 个 SNP，30% 无效）
set.seed(2); sim <- function(type, J = 40, p = .3) {
  g <- runif(J, .03, .12); bad <- rbinom(J, 1, p); a <- rep(0, J); gg <- g
  if (type == "平衡") a <- bad*rnorm(J, 0, .03)
  if (type == "定向") a <- bad*runif(J, .01, .05)
  if (type == "相关") { u <- bad*runif(J, .02, .08); gg <- g + u; a <- .6*u }     # 经由混杂因素：同时影响暴露和结局
  sx <- .004; sy <- .008
  bx <- gg + rnorm(J, 0, sx); by <- .3*gg + a + rnorm(J, 0, sy)
  x <- mr_input(bx = bx, bxse = rep(sx, J), by = by, byse = rep(sy, J))
  c(IVW = mr_ivw(x)$Estimate, Egger = mr_egger(x)$Estimate, Median = mr_median(x, iterations = 10)$Estimate)
}
S <- do.call(rbind, lapply(c("无", "平衡", "定向", "相关"), function(t) { r <- t(replicate(500, sim(t)));
  data.frame(type = t, method = colnames(r), mean = colMeans(r), sd = apply(r, 2, sd)) }))
print(S, row.names = FALSE); write.csv(S, "code/data/C09_sim.csv", row.names = FALSE)
