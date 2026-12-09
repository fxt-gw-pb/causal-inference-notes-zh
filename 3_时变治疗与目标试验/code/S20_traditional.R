# S20：常规方法在治疗-混杂反馈下的偏倚（在卷目录下运行：Rscript code/S20_traditional.R）
# 1. 表 20.1：未调整、按 L1 分层、线性回归，对照 g 零情形下的真值 0（g 公式在第 21 章正式介绍，这里只作对照）
t20 <- data.frame(N  = c(2400, 1600, 2400, 9600, 4800, 3200, 1600, 6400),
                  A0 = c(0, 0, 0, 0, 1, 1, 1, 1), L1 = c(0, 0, 1, 1, 0, 0, 1, 1),
                  A1 = c(0, 1, 0, 1, 0, 1, 0, 1), Y  = c(84, 84, 52, 52, 76, 76, 44, 44))
m <- function(rows) with(t20[rows, ], sum(N * Y) / sum(N))
cat(sprintf("未调整：E[Y|A0=1,A1=1] - E[Y|A0=0,A1=0] = %.1f - %.1f = %.1f\n",
            m(t20$A0 == 1 & t20$A1 == 1), m(t20$A0 == 0 & t20$A1 == 0),
            m(t20$A0 == 1 & t20$A1 == 1) - m(t20$A0 == 0 & t20$A1 == 0)))
for (l in 0:1) cat(sprintf("按 L1 = %d 分层：%.0f - %.0f = %.0f\n", l, m(t20$A0 == 1 & t20$L1 == l & t20$A1 == 1),
                           m(t20$A0 == 0 & t20$L1 == l & t20$A1 == 0),
                           m(t20$A0 == 1 & t20$L1 == l & t20$A1 == 1) - m(t20$A0 == 0 & t20$L1 == l & t20$A1 == 0)))
fit <- lm(Y ~ A0 + A1 + L1, data = t20, weights = N)       # 每格的均值即个体值，按人数加权等价于个体水平回归
cat(sprintf("回归 Y ~ A0 + A1 + L1：A0 %.1f，A1 %.1f，二者之和 %.1f\n", coef(fit)["A0"], coef(fit)["A1"], sum(coef(fit)[c("A0", "A1")])))
t20$cumA <- t20$A0 + t20$A1
th <- coef(lm(Y ~ cumA + L1, data = t20, weights = N))
cat(sprintf("回归 Y ~ cumA + L1（20.4 节）：theta1 = %.2f，“始终治疗”对“从不治疗”2 × theta1 = %.2f\n", th["cumA"], 2 * th["cumA"]))
gf <- function(a0, a1) sum(sapply(0:1, function(l) m(t20$A0 == a0 & t20$L1 == l & t20$A1 == a1) *
                                     sum(t20$N[t20$A0 == a0 & t20$L1 == l]) / sum(t20$N[t20$A0 == a0])))
cat(sprintf("g 公式（第 21 章）：E[Y^{1,1}] - E[Y^{0,0}] = %.0f - %.0f = %.0f\n", gf(1, 1), gf(0, 0), gf(1, 1) - gf(0, 0)))

# 2. 共用模拟数据（g 零情形、5 个时段、连续结局、无失访）：常规回归不论怎样调整都有偏，IP 加权的边际结构模型约为 0
source("../common/code/sim_longitudinal.R")
K <- 5
w <- sim_longitudinal(n = 50000, K = K, scenario = "null", outcome = "continuous", censor = FALSE, format = "wide", seed = 20)
A <- as.matrix(w[paste0("A", 0:(K - 1))]); L <- as.matrix(w[paste0("L", 0:(K - 1))])
w$cumA <- rowSums(A)
b_unadj <- coef(lm(Y ~ cumA, data = w))["cumA"]
b_adjL  <- coef(lm(reformulate(c("cumA", paste0("L", 0:(K - 1)), "V"), "Y"), data = w))["cumA"]   # 调整全部 L_k
f_full  <- reformulate(c(paste0("A", 0:(K - 1)), paste0("L", 0:(K - 1)), "V"), "Y")
b_full  <- sum(coef(lm(f_full, data = w))[paste0("A", 0:(K - 1))])                  # 逐期 A_k、L_k 全放入
# IP 加权：稳定化权重 = prod_k Pr[A_k | A_{k-1}] / Pr[A_k | A_{k-1}, L_k, V]，模型按数据生成机制正确设定
sw <- rep(1, nrow(w)); Alag <- cbind(0, A[, -K])
for (k in 1:K) {
  d <- data.frame(A = A[, k], Al = Alag[, k], L = L[, k], V = w$V)
  den <- glm(A ~ Al * (L + V), binomial, data = d); num <- glm(A ~ Al, binomial, data = d)
  pd <- predict(den, type = "response"); pn <- predict(num, type = "response")
  sw <- sw * ifelse(d$A == 1, pn / pd, (1 - pn) / (1 - pd))
}
b_ipw <- coef(lm(Y ~ cumA, data = w, weights = sw))["cumA"]
cat(sprintf("\n共用模拟数据（g 零情形，5 万人 × 5 个时段；真值：每多用药 1 个时段，E[Y] 变化 0）\n"))
cat(sprintf("  未调整 Y ~ cumA：                     %6.3f\n", b_unadj))
cat(sprintf("  调整 L0–L4、V：Y ~ cumA + L + V：      %6.3f\n", b_adjL))
cat(sprintf("  逐期 A、L 全放入回归（A 系数之和/5）：%6.3f\n", b_full / K))
cat(sprintf("  IP 加权边际结构模型：                  %6.3f（稳定化权重均值 %.3f）\n", b_ipw, mean(sw)))

# 3. 20.5 节：既往治疗 A0 测量有误时，调整 A0* 和 L1 也去不掉 A1 的虚假关联（图 20.8 的结构，A1 对 Y 无作用）
set.seed(205)
n  <- 200000
A0 <- rbinom(n, 1, 0.5)
U1 <- rnorm(n)                                             # 未测的免疫抑制程度
L1 <- rbinom(n, 1, plogis(-0.3 - 1.5 * A0 + 1.5 * U1))     # L1 = 1：CD4 低
A1 <- rbinom(n, 1, plogis(-1 + 2.5 * A0 + 1.5 * L1))       # 医生参考既往治疗和 CD4
Y  <- 60 - 10 * U1 + rnorm(n, 0, 5)                        # 治疗对 Y 无作用
cat("\n20.5 节：A1 的系数（真值 0）\n")
for (e in c(0, 0.1, 0.2)) {
  A0s <- ifelse(runif(n) < e, 1 - A0, A0)                  # 回忆有误：以概率 e 记反
  cat(sprintf("  A0 错分概率 %.1f：调整 A0* 和 L1，A1 的系数 %6.3f\n", e, coef(lm(Y ~ A1 + A0s + L1))["A1"]))
}
cat(sprintf("  不调整 A0，只调整 L1：            A1 的系数 %6.3f\n", coef(lm(Y ~ A1 + L1))["A1"]))
