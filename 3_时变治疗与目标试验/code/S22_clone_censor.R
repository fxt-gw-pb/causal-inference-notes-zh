# S22：目标试验模拟——时间零点错位与克隆-删失-加权（在卷目录下运行：Rscript code/S22_clone_censor.R）
# 模拟数据（月度离散时间，24 个月）：
#   L_k 为病情严重度，受既往治疗影响（治疗使其下降）；尚未开始治疗者每月以 expit(-2.5 + 0.6 L_k) 的概率开始，开始后一直用药；
#   当月死亡概率 expit(-4.5 + 0.7 L_k - 0.5 A_k)。没有未测混杂。每月的顺序：L_k -> 是否开始治疗 -> 是否死亡。
# 目标试验的两种策略（细节要点 22.5，宽限期 3 个月，即第 0、1、2 月）：
#   g1：“宽限期内开始治疗”：第 0、1 月按各人实际情况决定是否开始；到第 2 月仍未开始的，第 2 月开始；之后一直用药。
#   g0：“从不治疗”。
# 结局为 24 个月累积死亡风险。
set.seed(22); n <- 200000; K <- 24; G <- 3
sim <- function(n, strategy = NULL) {
  L <- rnorm(n); A <- rep(0, n); alive <- rep(TRUE, n); start <- rep(NA, n); death <- rep(NA, n)
  rows <- vector("list", K)
  for (k in 0:(K - 1)) {
    if (k > 0) L <- 0.7 * L - 0.3 * A + rnorm(n, 0, 0.6)
    init <- alive & A == 0 & runif(n) < plogis(-2.5 + 0.6 * L)          # 自然情况下是否开始
    if (!is.null(strategy)) {
      if (strategy == "g0") init[] <- FALSE
      if (strategy == "g1") { if (k == G - 1) init <- alive & A == 0; if (k >= G) init[] <- FALSE }
    }
    start[init] <- k; A[init] <- 1
    rows[[k + 1]] <- data.frame(id = which(alive), k = k, L = L[alive], A = A[alive])
    d <- alive & runif(n) < plogis(-4.5 + 0.7 * L - 0.5 * A)
    death[d] <- k; alive[d] <- FALSE
  }
  list(long = do.call(rbind, rows), start = start, death = death)
}
truth <- lapply(c(g1 = "g1", g0 = "g0"), function(s) {
  o <- sim(400000, s); sapply(0:(K - 1), function(k) mean(!is.na(o$death) & o$death <= k)) })

o <- sim(n); lg <- o$long; st <- o$start[lg$id]
lg$Y <- as.integer(!is.na(o$death[lg$id]) & o$death[lg$id] == lg$k)
risk_curve <- function(d, w = rep(1, nrow(d))) {     # 离散时间：各月加权死亡比例 h_k，风险 = 1 - prod(1 - h_k)
  h <- tapply(w * d$Y, factor(d$k, levels = 0:(K - 1)), sum) / tapply(w, factor(d$k, levels = 0:(K - 1)), sum)
  1 - cumprod(1 - h)
}
## 错误 1：按 24 个月内是否“曾经治疗”分组，都从时间零点算起
ever <- !is.na(o$start)
err1 <- cbind(risk_curve(lg[ever[lg$id], ]), risk_curve(lg[!ever[lg$id], ]))
## 错误 2：按宽限期内是否开始治疗分组，不克隆；宽限期内未开始治疗就死亡的人全归“从不治疗”组
early <- !is.na(o$start) & o$start < G
err2 <- cbind(risk_curve(lg[early[lg$id], ]),
              risk_curve(lg[!early[lg$id] & (is.na(st) | lg$k < st), ]))     # 晚开始者在开始时删失
## 克隆-删失-加权
# 克隆 1（g1）：第 0、1 月与 g1 都相容；第 2 月仍未开始者在该月删失（他们没有按 g1 开始治疗）
c1 <- lg[(!is.na(st) & st <= G - 1) | lg$k < G - 1, ]
# 克隆 0（g0）：开始治疗的那个月删失
c0 <- lg[is.na(st) | lg$k < st, ]
# 删失模型：每月“尚未开始治疗者在该月开始”的概率，用 L_k 拟合
risk_at <- lg[is.na(st) | lg$k <= st, ]
risk_at$init <- as.integer(!is.na(st[is.na(st) | lg$k <= st]) & st[is.na(st) | lg$k <= st] == risk_at$k)
pm <- glm(init ~ L, binomial, data = risk_at)
p_init <- function(d) predict(pm, newdata = d, type = "response")
# 克隆 0 的权重：截至第 k 月，prod 1 / Pr[该月不开始 | L_m]
c0 <- c0[order(c0$id, c0$k), ]; c0$w <- ave(1 / (1 - p_init(c0)), c0$id, FUN = cumprod)
# 克隆 1 的权重：只有第 2 月仍未开始者可能被删失；在第 2 月开始的人，从第 2 月起权重为 1 / Pr[第 2 月开始 | L_2]
c1 <- c1[order(c1$id, c1$k), ]; s1 <- o$start[c1$id]
f <- ifelse(c1$k == G - 1 & !is.na(s1) & s1 == G - 1, 1 / p_init(c1), 1)
c1$w <- ave(f, c1$id, FUN = cumprod)
ccw <- cbind(risk_curve(c1, c1$w), risk_curve(c0, c0$w))
ccw_unw <- cbind(risk_curve(c1), risk_curve(c0))

tab <- rbind(真值 = sapply(truth, function(x) x[K]),
             "错误1：曾经治疗 vs 从未治疗" = err1[K, ],
             "错误2：宽限期内开始 vs 未开始" = err2[K, ],
             "克隆-删失，不加权" = ccw_unw[K, ],
             "克隆-删失-加权" = ccw[K, ])
colnames(tab) <- c("g1 宽限期内开始", "g0 从不治疗")
tab <- cbind(tab, 风险差 = tab[, 1] - tab[, 2])
cat(sprintf("模拟队列 %d 人；第 0、1、2 月开始治疗 %d、%d、%d 人\n24 个月内开始治疗 %d 人；宽限期内未开始治疗即死亡 %d 人\n",
            n, sum(o$start == 0, na.rm = TRUE), sum(o$start == 1, na.rm = TRUE), sum(o$start == 2, na.rm = TRUE),
            sum(ever), sum(!is.na(o$death) & o$death < G & (is.na(o$start) | o$start > o$death))))
cat(sprintf("克隆：基线 %d 人进入 g1，%d 人进入 g0（第 0 月开始治疗者不进入 g0）\n",
            length(unique(c1$id)), length(unique(c0$id))))
cat("24 个月累积死亡风险（%）：\n"); print(round(100 * tab, 2))
cat(sprintf("权重：克隆 1 均值 %.2f、最大 %.1f；克隆 0 均值 %.2f、最大 %.1f\n",
            mean(c1$w), max(c1$w), mean(c0$w), max(c0$w)))
dir.create("code/data", showWarnings = FALSE)
write.csv(data.frame(month = 1:K, err1_1 = err1[, 1], err1_0 = err1[, 2], err2_1 = err2[, 1], err2_0 = err2[, 2],
                     ccw_1 = ccw[, 1], ccw_0 = ccw[, 2], true_1 = truth$g1, true_0 = truth$g0),
          "code/data/S22_curves.csv", row.names = FALSE)
