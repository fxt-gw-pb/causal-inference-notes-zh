# 第 4 章：表 4.1、4.2、4.3、4.4 的计算
std <- function(y, a, l, w) colSums(tapply(y, list(l, a), mean) * w)          # 标准化，w 为 l = 0, 1 的权重
L <- c(0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1)
A <- c(0,0,0,0,1,1,1,1,0,0,0,1,1,1,1,1,1,1,1,1)

## 表 2.2（希腊人）与表 4.2（罗马人）
Yg <- c(0,1,0,0,0,0,0,1,1,1,0,1,1,1,1,1,1,0,0,0)
Yr <- c(0,1,0,0,0,0,1,1,0,1,0,1,1,1,1,1,1,0,0,0)
g <- std(Yg, A, L, c(.4, .6)); r <- std(Yr, A, L, c(.4, .6))
rbind(greek = g, roman = r, all = (g + r) / 2)

## 表 4.3：同一份数据，不同的人群
Z <- c(0,1,0,0,0,0,1,1,1,1,0,1,1,1,0,0,0,0,0,0)
tapply(Z, list(L, A), mean)
pop <- list(all = c(8, 12)/20, treated = c(4, 9)/13, untreated = c(4, 3)/7, L0 = c(1, 0), L1 = c(0, 1))
sapply(pop, function(w) { s <- std(Z, A, L, w); c(a0 = s[["0"]], a1 = s[["1"]], RR = s[["1"]]/s[["0"]]) })
c(SMR.obs = sum(Z[A == 1]), SMR.exp = sum(c(.25, 2/3) * c(4, 9)))             # 5 / 7

## Mantel–Haenszel 合并风险比
num <- den <- 0
for (l in 0:1) { k <- L == l; n1 <- sum(A[k]); n0 <- sum(1 - A[k]); n <- n1 + n0
  num <- num + sum(Z[k & A == 1]) * n0 / n; den <- den + sum(Z[k & A == 0]) * n1 / n }
num / den                                                                     # 0.875

## 匹配：书中的 7 对
god <- c("Rheia","Kronos","Demeter","Hades","Hestia","Poseidon","Hera","Zeus","Artemis","Apollo","Leto","Ares","Athena","Hephaestus","Aphrodite","Polyphemus","Persephone","Hermes","Hebe","Dionysus")
m <- match(c("Hestia","Poseidon","Hera","Zeus","Ares","Aphrodite","Hermes"), god)
c(treated = mean(Z[m]), untreated = mean(Z[A == 0]))                          # 3/7 和 3/7

## 表 4.4：比值比不可折叠
V4 <- rep(1:0, each = 10); A4 <- rep(rep(0:1, each = 5), 2)
Y4 <- c(0,0,0,0,1, 0,1,1,0,1, 0,0,1,1,0, 1,1,1,0,1)
odds <- function(p) p / (1 - p)
p <- tapply(Y4, list(V4, A4), mean); p; odds(p[, "1"]) / odds(p[, "0"])
q <- tapply(Y4, A4, mean); q; odds(q[["1"]]) / odds(q[["0"]])
