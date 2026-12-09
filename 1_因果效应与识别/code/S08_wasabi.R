# 第 8 章：芥末试验的 IP 加权；危险率比的数值例子；无偏倚的选择（在卷目录下运行：Rscript code/S08_wasabi.R）
d <- expand.grid(Y = 0:1, C = 0:1, A = 0:1, L = 0:1)
d$n <- c(8,2, 0,0,   4,1, 4,1,   3,9, 2,6,   1,3, 4,12)     # 图 8.10，自上而下按 L、A、C 排列（L=1 时 A=0 在前）
rr <- function(d, w) { r <- function(a) with(d[d$A == a, ], sum(w[d$A == a] * Y) / sum(w[d$A == a])); r(1) / r(0) }
cat("全体：", rr(d, d$n), "\n")
u <- d[d$C == 0, ]
cat("未删失者：", round(rr(u, u$n), 2), "\n")
pc <- with(d, tapply(n * (C == 0), list(L, A), sum) / tapply(n, list(L, A), sum)); print(pc); print(round(1 / pc, 3))
u$ipw <- 1 / pc[cbind(u$L + 1, u$A + 1)]
cat("IP 加权：", rr(u, u$n * u$ipw), "  伪总体人数：", sum(u$n * u$ipw), "\n")
for (l in 0:1) cat("L =", l, "层内风险比：", rr(u[u$L == l, ], u$n[u$L == l]), "\n")
# 技术要点 8.1：U 为保护性单倍型，占一半
p1 <- rbind(U0 = c(A0 = .6, A1 = .3), U1 = c(.2, .1)); p2 <- c(U0 = .6, U1 = .2)      # 时刻 1 的死亡概率；时刻 1 存活者在时刻 2 的死亡概率（与 A 无关）
h1 <- colMeans(p1); s <- (1 - p1) / 2; pu <- s["U1", ] / colSums(s); h2 <- colSums(s * p2) / colSums(s); cum <- 1 - colSums(s * (1 - p2))
print(round(rbind(h1, pu, h2, cum), 3)); cat("HR1", round(h1[2]/h1[1], 2), " HR2", round(h2[2]/h2[1], 2), " RR2", round(cum[2]/cum[1], 2), "\n")
# 8.6 节
S <- .9 * outer(c(A0 = .6, A1 = .9), c(E0 = .8, E1 = .5)); or <- function(m) m[1,1]*m[2,2]/(m[1,2]*m[2,1])
print(S); cat("存活者 OR", or(S), " 死亡者 OR", round(or(1 - S), 2), "\n")
