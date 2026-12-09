# B1：检查共用模拟数据。在卷目录下运行：Rscript code/B1_check.R
# 1. 生成速度；2. 生存结局：未加权与 IP 加权估计“一直用药”“一直不用药”的 5 时段风险，对照真值；
# 3. g 零情形下 K = 2 的连续结局：常规回归调整 L1 给出非零“效应”，g 公式给出约 0。
source("../common/code/sim_longitudinal.R")

t0 <- proc.time()[["elapsed"]]
d <- sim_longitudinal(n = 50000, K = 5, seed = 1)
cat(sprintf("生成 5 万人 × 5 时段：%.2f 秒，%d 行；失访 %d 人，结局事件 %d 人\n",
            proc.time()[["elapsed"]] - t0, nrow(d), sum(d$C), sum(d$Y, na.rm = TRUE)))

# ---- 2. 按策略人工删失 + IP 加权（治疗、失访两部分权重），离散时间危险率连乘 ----
fA0 <- glm(A ~ L + V, binomial, data = d[d$Alag == 0, ])     # 开始用药
fA1 <- glm(A ~ L,     binomial, data = d[d$Alag == 1, ])     # 继续用药
fC  <- glm(C ~ L + A, binomial, data = d)                    # 失访
pA1 <- ifelse(d$Alag == 0, predict(fA0, d, type = "response"), predict(fA1, d, type = "response"))
pC0 <- 1 - predict(fC, d, type = "response")

risk_under <- function(a, weighted) {
  follow <- ave(d$A == a, d$id, FUN = cumprod) == 1          # 到本时段为止一直遵从策略
  pa <- if (a == 1) pA1 else 1 - pA1
  w_A <- ave(1 / pa, d$id, FUN = cumprod)                    # 治疗权重：到 A_k 为止
  w_C <- ave(1 / pC0, d$id, FUN = cumprod)                   # 失访权重：到 C_{k+1} 为止
  r <- d[follow & d$C == 0, ]
  w <- if (weighted) (w_A * w_C)[follow & d$C == 0] else rep(1, nrow(r))
  h <- tapply(w * r$Y, r$k, sum) / tapply(w, r$k, sum)       # 各时段的（加权）危险率
  1 - prod(1 - h)
}
tab <- data.frame(
  策略 = c("一直用药", "一直不用药"),
  未加权 = c(risk_under(1, FALSE), risk_under(0, FALSE)),
  IP加权 = c(risk_under(1, TRUE), risk_under(0, TRUE)),
  真值 = c(sim_true_value(5, "always"), sim_true_value(5, "never")))
tab$IP加权_减_真值 <- tab$IP加权 - tab$真值
print(format(tab, digits = 3), row.names = FALSE)

# ---- 2b. 有竞争事件的数据：把 D 当作删失再加权，估计“消除竞争事件”的风险；不加 D 的权重则得到总效应的风险 ----
dc <- sim_longitudinal(n = 50000, K = 5, compete = TRUE, seed = 3)
fA0c <- glm(A ~ L + V, binomial, data = dc[dc$Alag == 0, ]); fA1c <- glm(A ~ L, binomial, data = dc[dc$Alag == 1, ])
fCc <- glm(C ~ L + A, binomial, data = dc); fD <- glm(D ~ A + L + V, binomial, data = dc[dc$C == 0, ])
pa1c <- ifelse(dc$Alag == 0, predict(fA0c, dc, type = "response"), predict(fA1c, dc, type = "response"))
risk_comp <- function(a, elim_D) {
  follow <- ave(dc$A == a, dc$id, FUN = cumprod) == 1
  w <- ave(1 / (if (a == 1) pa1c else 1 - pa1c), dc$id, FUN = cumprod) *
       ave(1 / (1 - predict(fCc, dc, type = "response")), dc$id, FUN = cumprod)
  r <- dc[follow & dc$C == 0, ]; w <- w[follow & dc$C == 0]
  if (elim_D) {                                              # D 当删失：D 的权重乘到本行，只在 D = 0 的行估计 Y 的危险率
    wD <- ave(1 / (1 - predict(fD, r, type = "response")), r$id, FUN = cumprod)
    keep <- r$D == 0; h <- tapply((w * wD * r$Y)[keep], r$k[keep], sum) / tapply((w * wD)[keep], r$k[keep], sum)
    return(1 - prod(1 - h))
  }
  hY <- tapply(w * (r$D == 0 & r$Y %in% 1), r$k, sum) / tapply(w, r$k, sum)   # Y 的原因别危险率（分母含 D 发生者）
  hD <- tapply(w * r$D, r$k, sum) / tapply(w, r$k, sum)
  S <- cumprod(c(1, (1 - hY - hD)[-length(hY)]))                               # 进入各时段时 Y、D 都未发生的概率
  sum(S * hY)                                                                  # 累积发生率
}
cat("\n有竞争事件的数据（5 万人 × 5 时段）\n")
print(format(data.frame(
  策略 = c("一直用药", "一直不用药"),
  总效应_IP加权 = c(risk_comp(1, FALSE), risk_comp(0, FALSE)),
  总效应_真值 = c(sim_true_value(5, "always", measure = "risk_total"), sim_true_value(5, "never", measure = "risk_total")),
  消除D_IP加权 = c(risk_comp(1, TRUE), risk_comp(0, TRUE)),
  消除D_真值 = c(sim_true_value(5, "always"), sim_true_value(5, "never"))), digits = 3), row.names = FALSE)

# ---- 3. g 零情形、K = 2、连续结局：常规回归 vs g 公式 ----
w <- sim_longitudinal(n = 1e5, K = 2, scenario = "null", outcome = "continuous",
                      censor = FALSE, format = "wide", seed = 2)
reg <- coef(lm(Y ~ A0 + A1 + L0 + L1 + V, data = w))
# 非参数 g 公式（V、L0、A0、L1 都是 0/1，按格子求均值再按分布加权）
gform <- function(a0, a1) {
  m <- aggregate(Y ~ V + L0 + L1, data = w[w$A0 == a0 & w$A1 == a1, ], FUN = mean)
  pl1 <- aggregate(L1 ~ V + L0, data = w[w$A0 == a0, ], FUN = mean)
  pv <- aggregate(L0 ~ V, data = w, FUN = mean); fv <- mean(w$V)
  tot <- 0
  for (v in 0:1) for (l0 in 0:1) for (l1 in 0:1) {
    p_v <- if (v == 1) fv else 1 - fv
    q0 <- pv$L0[pv$V == v]; p_l0 <- if (l0 == 1) q0 else 1 - q0
    q1 <- pl1$L1[pl1$V == v & pl1$L0 == l0]; p_l1 <- if (l1 == 1) q1 else 1 - q1
    tot <- tot + m$Y[m$V == v & m$L0 == l0 & m$L1 == l1] * p_v * p_l0 * p_l1
  }
  tot
}
cat(sprintf("\ng 零情形（真值：任何策略的 E[Y] 都是 %.3f）\n", sim_true_value(2, "always", "null", "meanY")))
cat(sprintf("  常规回归 Y ~ A0 + A1 + L0 + L1 + V：A0 的系数 %.3f，A1 的系数 %.3f\n", reg["A0"], reg["A1"]))
cat(sprintf("  g 公式：E[Y^{1,1}] - E[Y^{0,0}] = %.3f\n", gform(1, 1) - gform(0, 0)))
