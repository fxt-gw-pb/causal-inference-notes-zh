# 卷四收尾：把主线的参数方法与卷四的机器学习方法放在一起（卷目录下运行）
# 先跑过 ../2_模型与估计/code/V2_methods.R 和 M02_nhefs.R、M04_nhefs.R、M05_nhefs.R；这里只补算双重 lasso，再汇总
source("../common/code/prep_nhefs.R"); suppressMessages({library(hdm); library(sandwich)}); d <- nhefs.nmv
num <- c("age", "smokeintensity", "smokeyrs", "wt71"); for (v in num) d[[v]] <- as.numeric(scale(d[[v]]))
W <- model.matrix(as.formula(paste("~ (sex + race + factor(education) + factor(exercise) + factor(active) +", paste(num, collapse = " + "), ")^2 +",
       paste0("I(", num, "^2) + I(", num, "^3)", collapse = " + "))), d)[, -1]                        # 与 M01_nhefs.R 相同
W <- W[, apply(W, 2, sd) > 0]; q <- qr(W); W <- W[, sort(q$pivot[seq_len(q$rank)])]
f <- lm(as.numeric(rlasso(W, d$wt82_71)$residuals) ~ as.numeric(rlasso(W, d$qsmk)$residuals)); s <- sqrt(vcovHC(f, type = "HC1")[2, 2])
v2 <- read.csv("../2_模型与估计/code/data/V2_methods.csv"); v2 <- v2[v2$k %in% c("crude", "reg", "gform", "ipw", "dr"), c("k", "est", "se", "lo", "hi")]
w <- function(k, e, s) data.frame(k, est = e, se = s, lo = e - 1.96*s, hi = e + 1.96*s)
P <- read.csv("code/data/M02_nhefs_PLM.csv", row.names = 1); I <- read.csv("code/data/M02_nhefs_IRM.csv", row.names = 1); T <- read.csv("code/data/M04_nhefs.csv"); G <- read.csv("code/data/M05_nhefs_gate.csv")
R <- rbind(v2, w("dlasso", coef(f)[[2]], s), w("plm", P["est", "ensemble"], P["se", "ensemble"]), w("irm", I["est", "ensemble"], I["se", "ensemble"]),
           w("tmle", T$est[3], T$se[3]), w("cf", G$est[1], G$se[1]))
print(cbind(k = R$k, round(R[-1], 2))); write.csv(R, "code/data/V4_methods.csv", row.names = FALSE)
