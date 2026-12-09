# S19：序贯随机试验中，静态策略与动态策略的“遵从者均值”（在卷目录下运行：Rscript code/S19_dynamic.R）
# 两个时点，治疗只依赖既往治疗（图 19.1 的情形）：A0 ~ Bernoulli(0.5)；A0 = 1 者 A1 = 1；A0 = 0 者 A1 ~ Bernoulli(p)
# 动态策略 g：A0 = 0；A1 = 1 当且仅当 L1 = 1（CD4 低）。比较 E[Y^g]、遵从 g 者的均值、g 公式
set.seed(19)
n <- 1e6
one_run <- function(p) {
  U  <- rnorm(n)
  A0 <- rbinom(n, 1, 0.5)
  L1 <- function(a0) as.integer(qL < plogis(-0.5 - 1.0 * a0 + 1.5 * U))   # 同一 qL：反事实与事实共用
  Yf <- function(a0, a1) 60 + 5 * a0 + 5 * a1 - 8 * U + eY
  qL <- runif(n); eY <- rnorm(n, 0, 5)
  L1obs <- L1(A0)
  A1 <- ifelse(A0 == 1, 1L, rbinom(n, 1, p))
  Y  <- Yf(A0, A1)                                     # 一致性
  truth_g  <- mean(Yf(0, L1(0)))                       # E[Y^g]：人人 A0 = 0，A1 = L1^{a0=0}
  truth_01 <- mean(Yf(0, 1))                           # E[Y^{a0=0, a1=1}]
  fol_g  <- A0 == 0 & A1 == L1obs                      # 遵从 g 的人
  fol_01 <- A0 == 0 & A1 == 1
  # g 公式：sum_l E[Y | A0 = 0, L1 = l, A1 = g(l)] Pr[L1 = l | A0 = 0]
  gf <- sum(sapply(0:1, function(l) mean(Y[A0 == 0 & L1obs == l & A1 == l]) * mean(L1obs[A0 == 0] == l)))
  c(p = p, 真值_静态 = truth_01, 遵从者_静态 = mean(Y[fol_01]),
    真值_动态 = truth_g, 遵从者_动态 = mean(Y[fol_g]), g公式_动态 = gf)
}
print(round(rbind(one_run(0.5), one_run(0.3), one_run(0.8)), 2))
