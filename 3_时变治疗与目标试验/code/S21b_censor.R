# S21b：时变删失的两种 IP 权重各构造出什么样的伪总体（在卷目录下运行：Rscript code/S21b_censor.R）
# 两个时点，全是二值变量；删失 C_{k+1} 依赖 (A_k, L_k)，所以 L 和 A 都有箭头指向 C。
# 对每个 (A_k, L_k) 层计算“加权后的未删失人数 / 该层原有人数”：
#   非稳定化 W^C：处处为 1 —— 伪总体里没有删失，L -> C、A -> C 两种箭头都没了；
#   稳定化 SW^C ：等于 Pr(C = 0 | A)，随 A 变而不随 L 变 —— 只去掉了 L -> C。
set.seed(2105); n <- 400000
L0 <- rbinom(n, 1, 0.4)
A0 <- rbinom(n, 1, plogis(-0.4 + 1.0 * L0))
C1 <- rbinom(n, 1, plogis(-1.8 + 1.0 * L0 + 0.8 * A0))
L1 <- rbinom(n, 1, plogis(-0.6 + 1.2 * L0 - 0.8 * A0))            # 只在 C1 = 0 时可观测
A1 <- rbinom(n, 1, plogis(-0.4 + 1.0 * L1 + 1.0 * A0))
C2 <- rbinom(n, 1, plogis(-1.8 + 1.0 * L1 + 0.8 * A1))
d <- data.frame(L0, A0, C1, L1, A1, C2)

## 时点 1 的删失：分母 Pr(C1 = 0 | A0, L0)，分子 Pr(C1 = 0 | A0)（两个模型都是饱和的）
den1 <- 1 - fitted(glm(C1 ~ A0 * L0, binomial, data = d))
num1 <- 1 - fitted(glm(C1 ~ A0, binomial, data = d))
d$W1 <- 1 / den1; d$SW1 <- num1 / den1
## 时点 2 的删失：在 C1 = 0 的人中，分母 Pr(C2 = 0 | A0, L0, A1, L1)，分子 Pr(C2 = 0 | A0, A1)
r <- subset(d, C1 == 0)
den2 <- 1 - fitted(glm(C2 ~ A0 * L0 * A1 * L1, binomial, data = r))
num2 <- 1 - fitted(glm(C2 ~ A0 * A1, binomial, data = r))
r$W <- r$W1 / den2; r$SW <- r$SW1 * num2 / den2

cat("时点 1（C1）：按 (A0, L0) 分层，W加权、SW加权 = 加权后的未删失人数 / 该层原有人数\n")
t1 <- aggregate(cbind(原有 = 1, 未删失 = C1 == 0, W = (C1 == 0) * W1, SW = (C1 == 0) * SW1) ~ A0 + L0, data = d, FUN = sum)
t1$W <- t1$W / t1$原有; t1$SW <- t1$SW / t1$原有
print(round(t1[order(t1$A0, t1$L0), ], 3), row.names = FALSE)
cat("\n时点 2（C2）：在 C1 = 0 的人中按 (A0, A1, L0, L1) 分 16 层，只看时点 2 的权重因子\n")
r$w2 <- 1 / den2; r$sw2 <- num2 / den2
t2 <- aggregate(cbind(原有 = 1, W = (C2 == 0) * w2, SW = (C2 == 0) * sw2) ~ A0 + A1 + L0 + L1, data = r, FUN = sum)
t2$W <- t2$W / t2$原有; t2$SW <- t2$SW / t2$原有
cat(sprintf("  W 的比值：最小 %.3f，最大 %.3f\n", min(t2$W), max(t2$W)))
sw <- aggregate(SW ~ A0 + A1, data = t2, FUN = function(x) c(最小 = min(x), 最大 = max(x)))
cat("  SW 的比值（同一 (A0, A1) 内 4 个 L 层的最小、最大值）：\n"); print(round(do.call(data.frame, sw), 3), row.names = FALSE)
cat(sprintf("\n伪总体规模：原始 %d 人；W 加权后 %.0f；SW 加权后 %.0f；实际未删失 %d\n",
            n, sum(r$W[r$C2 == 0]), sum(r$SW[r$C2 == 0]), sum(r$C2 == 0)))
