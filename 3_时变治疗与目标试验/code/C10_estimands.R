# C10：同一项试验，五种处理伴发事件的策略给出五个不同的估计目标（在卷目录下运行：Rscript code/C10_estimands.R）
# 模拟一项 2 型糖尿病新药对安慰剂的随机试验。结局为第 24 周的 HbA1c（%，越低越好）。
# 伴发事件 E：第 12 周 HbA1c 偏高者加用挽救用药（rescue），挽救用药使第 24 周 HbA1c 再降 1.0。
# 先为每人生成全部反事实（a = 0, 1；e = 0, 1），真值直接由反事实算出；再按随机分配得到观测数据并估计。
set.seed(1009); n <- 1e6
L0  <- rnorm(n)                                   # 基线严重程度
e12 <- rnorm(n, 0, 0.5); e24 <- rnorm(n, 0, 0.4); uE <- runif(n)
Y12 <- function(a) 8 + 0.6 * L0 - (0.7 + 0.3 * L0) * a + e12               # 第 12 周 HbA1c；病情越重，新药效果越大
Ecf <- function(a) as.integer(uE < plogis(-1.5 + 2 * (Y12(a) - 8)))        # 是否需要挽救用药
Y24 <- function(a, e) Y12(a) - 0.3 * a - 1.0 * e + e24                     # 第 24 周 HbA1c
resp <- function(y24, e) as.integer(y24 < 7 & e == 0)                       # 复合结局：达标且未用挽救药
wot  <- function(a, e) ifelse(e == 1, Y12(a), Y24(a, e))                     # 在治：用挽救药前最后一次测量

truth <- c(
  疗法策略 = mean(Y24(1, Ecf(1))) - mean(Y24(0, Ecf(0))),
  假想策略 = mean(Y24(1, 0)) - mean(Y24(0, 0)),
  复合变量策略 = mean(resp(Y24(1, Ecf(1)), Ecf(1))) - mean(resp(Y24(0, Ecf(0)), Ecf(0))),
  在治策略 = mean(wot(1, Ecf(1))) - mean(wot(0, Ecf(0))),
  主层策略 = { s <- Ecf(0) == 0 & Ecf(1) == 0; mean(Y24(1, 0)[s] - Y24(0, 0)[s]) })

# 观测数据：随机分配 A
A <- rbinom(n, 1, 0.5)
y12 <- ifelse(A == 1, Y12(1), Y12(0)); E <- ifelse(A == 1, Ecf(1), Ecf(0))
y24 <- ifelse(A == 1, Y24(1, E), Y24(0, E))
d <- data.frame(A, y12, E, y24)
dm <- function(v) mean(v[A == 1]) - mean(v[A == 0])
pE <- fitted(glm(E ~ A * y12, binomial, data = d))                             # Pr(E = 1 | A, Y12)
w <- ifelse(E == 0, 1 / (1 - pE), 0)                                           # 假想策略：IP 加权
ipw <- function(a) sum((w * y24)[A == a]) / sum(w[A == a])
est <- c(疗法策略 = dm(y24), 假想策略 = ipw(1) - ipw(0),
         复合变量策略 = dm(resp(y24, E)), 在治策略 = dm(ifelse(E == 1, y12, y24)),
         主层策略 = mean(y24[A == 1 & E == 0]) - mean(y24[A == 0 & E == 0]))
cat(sprintf("挽救用药比例：新药组 %.1f%%，安慰剂组 %.1f%%\n", 100 * mean(E[A == 1]), 100 * mean(E[A == 0])))
out <- data.frame(真值 = truth, 估计 = est,
                  估计方法 = c("两组均值差（意向性治疗）", "未用挽救药者按 1/Pr(E=0|A,Y12) 加权",
                               "两组达标比例差", "用挽救药者取第 12 周值", "只比较两组未用挽救药者（错误）"))
out$真值 <- round(out$真值, 3); out$估计 <- round(out$估计, 3)
print(out)
dir.create("code/data", showWarnings = FALSE)
write.csv(data.frame(strategy = names(truth), truth = truth, estimate = est), "code/data/C10_estimands.csv", row.names = FALSE)
