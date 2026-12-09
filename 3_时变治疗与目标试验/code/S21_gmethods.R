# S21：时变治疗的 g 公式、IP 加权与双稳健估计（在卷目录下运行：Rscript code/S21_gmethods.R）
# 第 1 部分用表 21.1（与表 20.1 相同）；第 2 部分用本卷共用的模拟数据，与真值比较。

## ---- 1. 表 21.1 ----
t21 <- data.frame(N  = c(2400, 1600, 2400, 9600, 4800, 3200, 1600, 6400),
                  A0 = c(0, 0, 0, 0, 1, 1, 1, 1), L1 = c(0, 0, 1, 1, 0, 0, 1, 1),
                  A1 = c(0, 1, 0, 1, 0, 1, 0, 1), Y  = c(84, 84, 52, 52, 76, 76, 44, 44))
wmean <- function(y, w) sum(w * y) / sum(w)
cell  <- function(d, a0, a1) d$A0 == a0 & d$A1 == a1
# g 公式：sum_l E[Y | a0, l, a1] Pr[L1 = l | a0]
gform <- function(a0, a1) sum(sapply(0:1, function(l) {
  r <- t21$A0 == a0 & t21$L1 == l
  wmean(t21$Y[r & t21$A1 == a1], t21$N[r & t21$A1 == a1]) * sum(t21$N[r]) / sum(t21$N[t21$A0 == a0])
}))
# IP 权重：分母 f(A0) f(A1 | A0, L1)，稳定化权重的分子 f(A0) f(A1 | A0)
p1_L  <- with(t21, ave(N * A1, A0, L1, FUN = sum) / ave(N, A0, L1, FUN = sum))   # Pr[A1 = 1 | A0, L1]
p1_A0 <- with(t21, ave(N * A1, A0, FUN = sum) / ave(N, A0, FUN = sum))           # Pr[A1 = 1 | A0]
fA1   <- ifelse(t21$A1 == 1, p1_L, 1 - p1_L)
t21$W  <- 1 / (0.5 * fA1)
t21$SW <- ifelse(t21$A1 == 1, p1_A0, 1 - p1_A0) / fA1
t21$NW <- t21$N * t21$W; t21$NSW <- t21$N * t21$SW
cat("图 21.3 的数值：原人群 N、非稳定化权重 W 与伪人群 NW、稳定化权重 SW 与伪人群 NSW\n")
print(t21[, c("A0", "L1", "A1", "N", "Y", "W", "NW", "SW", "NSW")], row.names = FALSE, digits = 4)
cat(sprintf("伪人群人数：非稳定化 %d，稳定化 %d\n", sum(t21$NW), sum(t21$NSW)))
res <- t(sapply(list(c(0, 0), c(0, 1), c(1, 0), c(1, 1)), function(a) {
  r <- cell(t21, a[1], a[2])
  c(a0 = a[1], a1 = a[2], 未调整 = wmean(t21$Y[r], t21$N[r]), g公式 = gform(a[1], a[2]),
    IP加权_W = wmean(t21$Y[r], t21$NW[r]), IP加权_SW = wmean(t21$Y[r], t21$NSW[r]))
}))
print(round(res, 2))
# 双稳健（21.3 节）：“始终治疗”，饱和模型
ind <- t21[rep(1:8, t21$N / 100), ]                                  # 每行代表 100 人，均值不变
pi0 <- mean(ind$A0); pi1 <- with(ind[ind$A0 == 1, ], tapply(A1, L1, mean))
ind$W0 <- 1 / pi0; ind$W1 <- 1 / (pi0 * pi1[as.character(ind$L1)])
m1 <- lm(Y ~ L1 + W1, data = ind[ind$A0 == 1 & ind$A1 == 1, ])        # m = 1：只用到时点 1 都治疗者
ind$B1 <- predict(m1, newdata = ind)                                 # 对 A0 = 1 者预测（令 A1 = 1）
m0 <- lm(B1 ~ 1, data = ind[ind$A0 == 1, ])                          # m = 0：本例没有 L0，W0 为常数
cat(sprintf("双稳健估计 E[Y^{1,1}] = %.1f\n", coef(m0)[1]))

## ---- 2. 共用模拟数据：5 个时段，连续结局，治疗有效，无失访 ----
source("../common/code/sim_longitudinal.R")
K <- 5; n <- 50000
w <- sim_longitudinal(n = n, K = K, outcome = "continuous", censor = FALSE, format = "wide", seed = 21)
Acol <- paste0("A", 0:(K - 1)); Lcol <- paste0("L", 0:(K - 1))
A <- as.matrix(w[Acol]); L <- as.matrix(w[Lcol])
truth <- c(always = sim_true_value(K, "always", measure = "meanY"), never = sim_true_value(K, "never", measure = "meanY"))

# 治疗模型：Pr[A_k = 1 | A_{k-1}, L_k, V]，每个时点一个 logistic 模型；wrongA = TRUE 时故意漏掉 L_k
ps_fit <- function(wrongA = FALSE) sapply(1:K, function(k) {
  d <- data.frame(A = A[, k], Al = if (k == 1) 0 else A[, k - 1], L = L[, k], V = w$V)
  f <- if (wrongA) A ~ Al * V else if (k == 1) A ~ L + V else A ~ Al * (L + V)
  predict(glm(f, binomial, data = d), type = "response")
})
# 遵从策略 abar 至时点 m 的累积权重  W^{abar_m} = prod_{k<=m} 1 / f(a_k | ...)
cumW <- function(ps, abar) t(apply(sweep(ps, 2, abar, function(p, a) ifelse(a == 1, p, 1 - p)), 1, function(x) cumprod(1 / x)))
follow <- function(abar) t(apply(sweep(A, 2, abar, "=="), 1, cumprod))   # 第 m 列：至时点 m 是否一直遵从

# 结局模型的历史：正确设定为全部 L 历史与 V；wrongY = TRUE 时只用当期 L_m
hist_f <- function(m, wrongY, extra = NULL) {
  x <- if (wrongY) c(Lcol[m], "V") else c(Lcol[1:m], "V")
  reformulate(c(x, extra), "Q")
}
# ICE（迭代条件期望）与双稳健 ICE（加入权重为协变量）
ice <- function(abar, ps = NULL, wrongY = FALSE) {
  fl <- follow(abar); Wm <- if (!is.null(ps)) cumW(ps, abar)
  Q <- w$Y
  for (m in K:1) {
    d <- data.frame(w, Q = Q, Wc = if (is.null(ps)) 0 else Wm[, m])
    fit <- lm(hist_f(m, wrongY, if (!is.null(ps)) "Wc"), data = d[fl[, m] == 1, ])
    # 治疗模型漏掉 L 时，遵从者的权重只取决于二分的 V，与 V 共线，lm 会去掉它并给出警告
    Q <- suppressWarnings(predict(fit, newdata = d))  # 对全体预测；下一步只用至 m-1 遵从者
  }
  mean(Q)
}
ipw <- function(abar, ps) { Wm <- cumW(ps, abar); f <- follow(abar)[, K] == 1; wmean(w$Y[f], Wm[f, K]) }
# 参数 g 公式（蒙特卡洛）：L_k 模型 logistic(过去全部 L、A_{k-1}、V)，Y 模型线性(全部 A、L、V)
# abar = NULL 时为自然过程：治疗按拟合的治疗模型抽取
amods <- lapply(1:K, function(k) glm(if (k == 1) reformulate(c("L0", "V"), "A0")
                                     else reformulate(sprintf("%s * (%s + V)", Acol[k - 1], Lcol[k]), Acol[k]), binomial, data = w))
pgf <- function(abar = NULL) {
  mods <- lapply(2:K, function(k) glm(reformulate(c(Lcol[1:(k - 1)], Acol[k - 1], "V"), Lcol[k]), binomial, data = w))
  my <- lm(reformulate(c(Acol, Lcol, "V"), "Y"), data = w)
  set.seed(1); s <- w[, c("V", "L0")]
  for (k in 1:K) {
    s[[Acol[k]]] <- if (is.null(abar)) rbinom(n, 1, predict(amods[[k]], newdata = s, type = "response")) else abar[k]
    if (k < K) s[[Lcol[k + 1]]] <- rbinom(n, 1, predict(mods[[k]], newdata = s, type = "response"))
  }
  mean(predict(my, newdata = s))
}
ab <- list(always = rep(1, K), never = rep(0, K))
ps_ok <- ps_fit(FALSE); ps_bad <- ps_fit(TRUE)
tab <- sapply(names(ab), function(s) c(
  真值 = truth[[s]],
  未调整 = mean(w$Y[follow(ab[[s]])[, K] == 1]),
  参数g公式 = pgf(ab[[s]]),
  ICE = ice(ab[[s]]),
  IP加权 = ipw(ab[[s]], ps_ok),
  双稳健 = ice(ab[[s]], ps_ok),
  IP加权_治疗模型错 = ipw(ab[[s]], ps_bad),
  ICE_结局模型错 = ice(ab[[s]], wrongY = TRUE),
  双稳健_治疗模型错 = ice(ab[[s]], ps_bad),
  双稳健_结局模型错 = ice(ab[[s]], ps_ok, wrongY = TRUE),
  双稳健_两者都错 = ice(ab[[s]], ps_bad, wrongY = TRUE)))
tab <- cbind(tab, 差 = tab[, "always"] - tab[, "never"])
cat(sprintf("\n共用模拟数据（%d 人 × %d 个时段）：“始终用药”与“从不用药”下 Y 的均值\n", n, K))
cat(sprintf("遵从“始终用药” %d 人，遵从“从不用药” %d 人\n", sum(follow(ab$always)[, K]), sum(follow(ab$never)[, K])))
print(round(tab, 3))
cat(sprintf("自然过程检查：观测均值 %.3f，参数 g 公式（自然过程）%.3f\n", mean(w$Y), pgf(NULL)))

## ---- 3. 存出补充图所需的数据 ----
dir.create("code/data", showWarnings = FALSE)
write.csv(data.frame(方法 = rownames(tab), round(tab, 4)), "code/data/S21_estimates.csv", row.names = FALSE)
# 每人实际治疗史的 IP 权重：非稳定化 W 与稳定化 SW（分子为 Pr[A_k | A_{k-1}]）
num <- sapply(1:K, function(k) {
  d <- data.frame(A = A[, k], Al = if (k == 1) 0 else A[, k - 1])
  predict(glm(if (k == 1) A ~ 1 else A ~ Al, binomial, data = d), type = "response")
})
fobs <- function(p) ifelse(A == 1, p, 1 - p)
Wall <- apply(1 / fobs(ps_ok), 1, prod); SWall <- apply(fobs(num) / fobs(ps_ok), 1, prod)
write.csv(data.frame(W = signif(Wall, 5), SW = signif(SWall, 5)), "code/data/S21_weights.csv", row.names = FALSE)
cat(sprintf("\n权重：W 均值 %.1f（理论值 2^%d = %d），最大 %.0f；SW 均值 %.3f，最大 %.1f\n",
            mean(Wall), K, 2^K, max(Wall), mean(SWall), max(SWall)))
