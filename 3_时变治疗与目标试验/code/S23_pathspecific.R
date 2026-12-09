# S23：技术要点 23.3，有 L -> Y 时前门公式识别的是什么（在卷目录下运行：Rscript code/S23_pathspecific.R）
# 图 23.6：H -> L, H -> Y, L -> A, A -> Y, L -> Y，全是二值变量；不抽样，对联合分布精确求和。
# L 为 BMI 是否超标，A 为是否开药，H 为未测的生活方式，Y 为结局。
pH <- function(h) ifelse(h == 1, 0.5, 0.5)
pL <- function(l, h) { p <- plogis(-1 + 2 * h); ifelse(l == 1, p, 1 - p) }
pA <- function(a, n) { p <- plogis(-1.5 + 3 * n); ifelse(a == 1, p, 1 - p) }        # 医生只看报告的 BMI（N）
eY <- function(a, l, h, direct) plogis(-1 - 1.2 * a + direct * l + 1.5 * h)           # direct 为 L -> Y 的系数
res <- t(sapply(c(0, 0.8), function(direct) {
  g <- expand.grid(h = 0:1, l = 0:1, a = 0:1)
  g$p <- with(g, pH(h) * pL(l, h) * pA(a, l)); g$ey <- with(g, eY(a, l, h, direct))   # 现实中 N = L
  P <- function(cond) sum(g$p[cond])
  EY_al <- function(a, l) sum((g$p * g$ey)[g$a == a & g$l == l]) / P(g$a == a & g$l == l)
  # 只干预报告给医生的 BMI：E[Y^n] = sum_{h,l,a} Pr(h) Pr(l | h) Pr(A = a | N = n) E[Y | a, l, h]
  EYn <- function(n) sum(sapply(0:1, function(h) sapply(0:1, function(l) sapply(0:1, function(a)
    pH(h) * pL(l, h) * pA(a, n) * eY(a, l, h, direct)))))
  # 干预 L 本身（同时改变 A 与 L -> Y）：E[Y^l]
  EYl <- function(l) sum(sapply(0:1, function(h) sapply(0:1, function(a) pH(h) * pA(a, l) * eY(a, l, h, direct))))
  front <- function(n) sum(sapply(0:1, function(a) P(g$a == a & g$l == n) / P(g$l == n) *
    sum(sapply(0:1, function(l) EY_al(a, l) * P(g$l == l)))))
  naive <- function(l) sum((g$p * g$ey)[g$l == l]) / P(g$l == l)
  c(只干预N = EYn(1) - EYn(0), 前门公式 = front(1) - front(0),
    干预L本身 = EYl(1) - EYl(0), 直接比较 = naive(1) - naive(0))
}))
rownames(res) <- c("无 L -> Y（图 9.14）", "有 L -> Y（图 23.6）")
cat("各列均为“1 减 0”的差：只干预N = E[Y^(n=1)] - E[Y^(n=0)]，干预L本身 = E[Y^(l=1)] - E[Y^(l=0)]\n")
print(round(res, 4))
