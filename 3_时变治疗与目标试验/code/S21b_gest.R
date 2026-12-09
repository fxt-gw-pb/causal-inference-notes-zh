# S21b：时变治疗的 g 估计（在卷目录下运行：Rscript code/S21b_gest.R）
# 结构嵌套均值模型（SNMM）的参数是线性的，g 估计方程有闭式解：
#   sum_i d_k(history) (A_k - Pr[A_k = 1 | history]) H_k(psi) = 0

## ---- 1. 表 21.1（细节要点 21.3 的饱和模型） ----
t21 <- data.frame(N  = c(2400, 1600, 2400, 9600, 4800, 3200, 1600, 6400),
                  A0 = c(0, 0, 0, 0, 1, 1, 1, 1), L1 = c(0, 0, 1, 1, 0, 0, 1, 1),
                  A1 = c(0, 1, 0, 1, 0, 1, 0, 1), Y  = c(84, 84, 52, 52, 76, 76, 44, 44))
d <- t21[rep(1:8, t21$N / 100), ]                             # 每行代表 100 人
p1 <- ave(d$A1, d$A0, d$L1)                                    # Pr[A1 = 1 | A0, L1]（饱和）
X1 <- with(d, cbind(A1, A1 * L1, A1 * A0, A1 * A0 * L1))       # gamma_1 = a1 (psi11 + psi12 l1 + psi13 a0 + psi14 a0 l1)
D1 <- with(d, cbind(1, L1, A0, A0 * L1)) * (d$A1 - p1)         # 估计方程的“工具”
psi1 <- solve(t(D1) %*% X1, t(D1) %*% d$Y)
H1 <- d$Y - X1 %*% psi1
p0 <- mean(d$A0)
psi0 <- sum((d$A0 - p0) * H1) / sum((d$A0 - p0) * d$A0)
cat("表 21.1：psi11, psi12, psi13, psi14 =", round(psi1, 6), "；psi0 =", round(psi0, 6), "\n")

## ---- 2. 共用模拟数据，K = 2，连续结局 ----
# 真值（治疗有效）：E[Y^{a0,a1}] = 18.976 + 1.815 a0 + 1.5 a1，“始终”减“从不” = 3.315
# 时点 1 的效应：A1 只直接作用于 Y（系数 1.5），所以 gamma_1 = 1.5 a1 正确设定；
# 时点 0 的效应还经过 L1，随 (L0, V) 而变，用对 (L0, V) 饱和的 gamma_0 = a0 (b0 + b1 L0 + b2 V + b3 L0 V)。
source("../common/code/sim_longitudinal.R")
gest <- function(w) {
  # 治疗模型（与数据生成机制一致）
  p0 <- predict(glm(A0 ~ L0 + V, binomial, data = w), type = "response")
  p1 <- predict(glm(A1 ~ A0 * (L1 + V), binomial, data = w), type = "response")
  # 时点 1：H1(psi1) = Y - psi1 A1，令 H1 与 A1 在给定历史时不相关
  psi1 <- sum((w$A1 - p1) * w$Y) / sum((w$A1 - p1) * w$A1)
  H1 <- w$Y - psi1 * w$A1
  # 时点 0：H0 = H1 - A0 (b0 + b1 L0 + b2 V + b3 L0 V)
  Z0 <- with(w, cbind(1, L0, V, L0 * V))
  b0 <- solve(t(Z0 * (w$A0 - p0)) %*% (Z0 * w$A0), t(Z0 * (w$A0 - p0)) %*% H1)
  # “始终”减“从不” = E[gamma_0(L0, V)] + psi1
  list(psi1 = psi1, g0 = mean(Z0 %*% b0), effect = mean(Z0 %*% b0) + psi1)
}
for (sc in c("effect", "null")) {
  w <- sim_longitudinal(n = 50000, K = 2, scenario = sc, outcome = "continuous", censor = FALSE, format = "wide", seed = 212)
  g <- gest(w)
  truth <- if (sc == "effect") 3.315 else 0
  naive <- coef(lm(Y ~ A0 + A1 + L0 + L1 + V, data = w))
  cat(sprintf("\n情形 %s（5 万人 × 2 个时段）\n", if (sc == "effect") "治疗有效" else "g 零情形"))
  cat(sprintf("  g 估计：时点 1 的效应 psi1 = %.3f（真值 %.1f）\n", g$psi1, if (sc == "effect") 1.5 else 0))
  cat(sprintf("  g 估计：时点 0 的效应 E[gamma_0(L0, V)] = %.3f（真值 %.3f）\n", g$g0, if (sc == "effect") 1.815 else 0))
  cat(sprintf("  “始终用药”减“从不用药”：g 估计 %.3f，真值 %.3f；常规回归 A0 + A1 的系数之和 %.3f\n",
              g$effect, truth, naive["A0"] + naive["A1"]))
}

## ---- 3. 技术要点 21.8：线性 SNMM 的闭式 g 估计量（3 个时点） ----
# 数据生成：U 未测，影响 L 与 Y；A_k 只依赖 (L_k, A_{k-1})，所以序贯可交换性成立。
#   L_k = 0.5 L_{k-1} + 0.7 A_{k-1} + U + e_k；logit Pr[A_k = 1] = -0.5 + 0.8 L_k + 0.5 A_{k-1}
#   Y = 2U + sum_k A_k (1 + 0.5 L_k) + e，于是 gamma_k = beta' R_k，R_k = (1, L_k)，beta = (1, 0.5)
# 估计方程 sum_{i,k} X_ik Q_ik {Y_i - beta' S_ik} = 0，其中 S_ik = sum_{j>=k} A_ij R_ij，X_ik = A_ik - expit(alpha' W_ik)，Q_ik = R_ik
set.seed(218); n <- 50000; K <- 2
U <- rnorm(n); L <- A <- matrix(0, n, K + 1); Lp <- Ap <- rep(0, n)
for (k in 0:K) {
  L[, k + 1] <- 0.5 * Lp + 0.7 * Ap + U + rnorm(n)
  A[, k + 1] <- rbinom(n, 1, plogis(-0.5 + 0.8 * L[, k + 1] + 0.5 * Ap))
  Lp <- L[, k + 1]; Ap <- A[, k + 1]
}
Y <- 2 * U + rowSums(A * (1 + 0.5 * L)) + rnorm(n)
long <- do.call(rbind, lapply(0:K, function(k) {
  Aprev <- if (k == 0) 0 else A[, k]
  js <- (k + 1):(K + 1)
  S  <- cbind(rowSums(A[, js, drop = FALSE]), rowSums(A[, js, drop = FALSE] * L[, js, drop = FALSE]))
  Sb <- cbind(length(js), rowSums(L[, js, drop = FALSE]))     # 原书印法：S_ik = sum_{j>=k} R_ij（不乘 A_ij）
  # 结局工作模型 D_k：每个时点单独一组系数，含 (1, L_0..L_k, A_0..A_{k-1}, A_j L_j, j<k)
  Dk <- cbind(1, L[, 1:(k + 1), drop = FALSE], A[, seq_len(k), drop = FALSE], (A * L)[, seq_len(k), drop = FALSE])
  D <- matrix(0, n, 15); off <- c(0, 2, 7)[k + 1]; D[, off + seq_len(ncol(Dk))] <- Dk
  data.frame(id = 1:n, k = k, A = A[, k + 1], L = L[, k + 1], Aprev = Aprev, Y = Y,
             S1 = S[, 1], S2 = S[, 2], Sb1 = Sb[, 1], Sb2 = Sb[, 2], D = I(D))
}))
Q <- cbind(1, long$L); S <- cbind(long$S1, long$S2); Sb <- cbind(long$Sb1, long$Sb2)
ps_ok  <- fitted(glm(A ~ L + Aprev, binomial, data = long))   # 与生成机制一致
ps_bad <- fitted(glm(A ~ Aprev, binomial, data = long))       # 漏掉 L_k
closed <- function(ps, book = FALSE) {
  X <- long$A - ps
  if (book) c(solve(t(long$A * X * Q) %*% Sb, t(X * Q) %*% long$Y))
  else      c(solve(t(X * Q) %*% S, t(X * Q) %*% long$Y))
}
dr <- function(ps, D) {                                       # (beta, varsigma) 联立求解
  X <- long$A - ps; M <- cbind(X * Q, D)
  solve(t(M) %*% cbind(S, D), t(M) %*% long$Y)[1:2]
}
D_ok <- unclass(long$D); D_bad <- outer(long$k, 0:K, "==") * 1  # 错的结局模型：每个时点只有截距
res <- rbind("闭式 g 估计（治疗模型对）"            = closed(ps_ok),
             "原书印法（治疗模型对）"               = closed(ps_ok, book = TRUE),
             "闭式 g 估计（治疗模型错）"            = closed(ps_bad),
             "多重稳健：治疗模型对、结局模型错"     = dr(ps_ok, D_bad),
             "多重稳健：治疗模型错、结局模型对"     = dr(ps_bad, D_ok),
             "多重稳健：两者都错"                   = dr(ps_bad, D_bad))
colnames(res) <- c("beta0", "beta1")
cat("\n技术要点 21.8：3 个时点、5 万人，真值 beta0 = 1, beta1 = 0.5\n"); print(round(res, 3))
