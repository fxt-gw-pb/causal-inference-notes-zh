# 第 3 章：表 3.1 的数据在不同假定之下能得出什么
L <- c(0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1)
A <- c(0,0,0,0,1,1,1,1,0,0,0,1,1,1,1,1,1,1,1,1)
Y <- c(0,1,0,0,0,0,0,1,1,1,0,1,1,1,1,1,1,0,0,0)
n <- length(Y)

## 不作可交换性假定：缺失的反事实结局可以全是 0，也可以全是 1
bound <- function(a) c(low = sum(Y[A == a]), high = sum(Y[A == a]) + sum(A != a)) / n
b1 <- bound(1); b0 <- bound(0); rbind(b1, b0)
c(RD.low = b1[["low"]] - b0[["high"]], RD.high = b1[["high"]] - b0[["low"]])   # 区间宽度恒为 1
c(RR.low = b1[["low"]] / b0[["high"]], RR.high = b1[["high"]] / b0[["low"]])

## 边际可交换性 / 条件可交换性
m <- tapply(Y, A, mean); m["1"] / m["0"]                                       # 1.26
s <- colSums(tapply(Y, list(L, A), mean) * as.vector(prop.table(table(L)))); s["1"] / s["0"]   # 1

## 图 3.1：危重者全部接受移植，正性不成立
A2 <- A; A2[L == 1] <- 1
Y2 <- Y
c(n = sum(L == 1), death = sum(Y2[L == 1]))            # 12 人，8 人死亡
f  <- ifelse(A2 == 1, ave(A2, L), 1 - ave(A2, L))      # f(A|L)，每个人都大于 0
c(a1 = mean((A2 == 1) * Y2 / f), a0 = mean((A2 == 0) * Y2 / f))   # 0.5 和 0.1
mean(Y2[L == 0 & A2 == 0]) * mean(L == 0)              # = E[Y|A=0,L=0] Pr[L=0] = 0.1
