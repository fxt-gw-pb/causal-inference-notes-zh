# S21b：大 g 公式与前门公式（在卷目录下运行：Rscript code/S21b_frontdoor.R）
# 图 7.14：U -> A, U -> Y, A -> M, M -> Y，全是二值变量。不抽样，直接用联合分布做精确计算。
fd_check <- function(direct = 0) {
  g <- expand.grid(u = 0:1, a = 0:1, m = 0:1, y = 0:1)
  pu <- function(u) ifelse(u == 1, 0.4, 0.6)
  pa <- function(a, u) { p <- plogis(-1 + 2 * u); ifelse(a == 1, p, 1 - p) }
  pm <- function(m, a) { p <- plogis(-1.5 + 2.5 * a); ifelse(m == 1, p, 1 - p) }
  py <- function(y, m, u, a) { p <- plogis(-2 + 1.5 * m + 2 * u + direct * a); ifelse(y == 1, p, 1 - p) }
  g$p <- with(g, pu(u) * pa(a, u) * pm(m, a) * py(y, m, u, a))      # 事实变量 (U, A, M, Y) 的联合分布
  P <- function(cond) sum(g$p[cond])
  # 大 g 公式：sum_{m,u} Pr[Y=1 | m, a, u] Pr[m | a, u] Pr[u]（要用到 U）
  big_g <- function(a) sum(sapply(0:1, function(m) sapply(0:1, function(u)
    P(g$y == 1 & g$m == m & g$a == a & g$u == u) / P(g$m == m & g$a == a & g$u == u) *
      P(g$m == m & g$a == a & g$u == u) / P(g$a == a & g$u == u) * P(g$u == u))))
  # 前门公式：只用观测变量 (A, M, Y)
  front <- function(a) sum(sapply(0:1, function(m) P(g$m == m & g$a == a) / P(g$a == a) *
    sum(sapply(0:1, function(a2) P(g$y == 1 & g$m == m & g$a == a2) / P(g$m == m & g$a == a2) * P(g$a == a2)))))
  naive <- function(a) P(g$y == 1 & g$a == a) / P(g$a == a)
  c(大g公式 = big_g(1) - big_g(0), 前门公式 = front(1) - front(0), 直接比较 = naive(1) - naive(0))
}
cat("Pr[Y^{a=1} = 1] - Pr[Y^{a=0} = 1]\n")
print(round(rbind("前门假定成立（A 只经 M 影响 Y）" = fd_check(0), "加一条 A -> Y 的箭头" = fd_check(1)), 4))

# 技术要点 21.12：E[Y^a | M^a = m] 与 E[Y | M = m]（前门假定成立时）
g <- expand.grid(u = 0:1, a = 0:1, m = 0:1)
g$p <- with(g, ifelse(u == 1, 0.4, 0.6) * ifelse(a == 1, plogis(-1 + 2 * u), 1 - plogis(-1 + 2 * u)) *
              ifelse(m == 1, plogis(-1.5 + 2.5 * a), 1 - plogis(-1.5 + 2.5 * a)))
g$ey <- plogis(-2 + 1.5 * g$m + 2 * g$u)                               # E[Y | m, u]
P <- function(cond) sum(g$p[cond])
cat("\n        E[Y^a|M^a=m]  sum_b E[Y|m,b]Pr(b)  E[Y|M=m]\n")
for (m in 0:1) {
  swig <- sum(sapply(0:1, function(u) plogis(-2 + 1.5 * m + 2 * u) * P(g$u == u)))   # M^a 与 U 独立
  eyma <- function(a2) sum((g$p * g$ey)[g$m == m & g$a == a2]) / P(g$m == m & g$a == a2)
  fd <- sum(sapply(0:1, function(a2) eyma(a2) * P(g$a == a2)))
  obs <- sum((g$p * g$ey)[g$m == m]) / P(g$m == m)
  cat(sprintf("  m = %d     %.4f            %.4f          %.4f\n", m, swig, fd, obs))
}
