# 第 2 章：表 2.2 的分层、标准化与 IP 加权
L <- c(0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1)
A <- c(0,0,0,0,1,1,1,1,0,0,0,1,1,1,1,1,1,1,1,1)
Y <- c(0,1,0,0,0,0,0,1,1,1,0,1,1,1,1,1,1,0,0,0)

tapply(Y, A, mean)                                   # 粗风险：3/7 和 7/13
mean(Y[A == 1]) / mean(Y[A == 0])                    # 关联风险比 1.26
tapply(L, A, mean)                                   # 危重者的比例：0.43 和 0.69

(risk <- tapply(Y, list(L = L, A = A), mean))        # 各层的风险
(pL <- prop.table(table(L)))                         # 标准：整个总体的 L 分布

## 标准化
std <- colSums(risk * as.vector(pL)); std; std["1"] / std["0"]

## IP 加权
pA1 <- ave(A, L)                                     # 每层中接受治疗的概率
W <- ifelse(A == 1, 1 / pA1, 1 / (1 - pA1))
tapply(W, list(L = L, A = A), unique); sum(W)        # 伪总体 40 人
tapply(W, list(L = L, A = A), sum)                   # 伪总体中 L 与 A 独立
ipw <- tapply(W * Y, A, sum) / tapply(W, A, sum); ipw; ipw["1"] / ipw["0"]
tapply(W * L, A, sum) / tapply(W, A, sum)            # 加权后危重者的比例
