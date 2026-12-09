# M08：ACTG175（speff2trial 包中的公开数据）。W = 1 齐多夫定 + 去羟肌苷，W = 0 齐多夫定 + 扎西他滨；结局为第 20 周 CD4 计数
suppressMessages({library(grf); library(policytree); library(speff2trial)}); set.seed(175); data(ACTG175); d <- ACTG175[ACTG175$arms %in% 1:2, ]; W <- as.integer(d$arms == 1); Y <- d$cd420
X <- as.matrix(d[c("age", "wtkg", "karnof", "cd40", "cd80", "preanti", "hemo", "homo", "drugs", "race", "gender", "symptom")]); n <- nrow(d); cat("n =", n, " 两组", table(W), "\n"); print(t.test(Y[W == 1], Y[W == 0])$conf.int)
cf <- causal_forest(X, Y, W, W.hat = .5, num.trees = 4000, seed = 1); print(average_treatment_effect(cf)); print(test_calibration(cf)); G <- double_robust_scores(cf); s <- G[, 2] - G[, 1]
for (k in 1:2) { p <- policy_tree(X, G, depth = k); print(p); a <- predict(p, X) - 1; cat("深度", k, "样本内：处理比例", mean(a), " 相对全部处理的改进", mean((a - 1) * s), "\n") }
# 反复 5 折：4/5 学习规则，1/5 评价（相对于“全部用 W = 1”）
REP <- 50; r <- t(sapply(1:REP, function(b) { f <- sample(rep(1:5, length = n)); o <- matrix(NA, n, 2); ins <- matrix(NA, 5, 2)
  for (j in 1:5) { tr <- f != j; c1 <- causal_forest(X[tr, ], Y[tr], W[tr], W.hat = .5, num.trees = 1000, seed = b); g <- double_robust_scores(c1); m1 <- predict(c1, X[!tr, ])
    for (k in 1:2) { p <- policy_tree(X[tr, ], g, depth = k, split.step = if (k == 2) 5 else 1); o[!tr, k] <- predict(p, X[!tr, ]) - 1; ins[j, k] <- mean((predict(p, X[tr, ]) - 2) * (g[, 2] - g[, 1])) } }
  v <- (o - 1) * s; c(in1 = mean(ins[, 1]), in2 = mean(ins[, 2]), out1 = mean(v[, 1]), out2 = mean(v[, 2]), se1 = sd(v[, 1]) / sqrt(n), se2 = sd(v[, 2]) / sqrt(n), p1 = mean(o[, 1]), p2 = mean(o[, 2])) }))
print(round(colMeans(r), 2)); print(round(apply(r, 2, sd), 2)); write.csv(r, "code/data/M08_actg.csv", row.names = FALSE)
# 预测效应的分布，以及按预测值（折外）分四组的平均效应
set.seed(176); f <- sample(rep(1:5, length = n)); h <- numeric(n); for (j in 1:5) { tr <- f != j; h[!tr] <- predict(causal_forest(X[tr, ], Y[tr], W[tr], W.hat = .5, num.trees = 4000, seed = j), X[!tr, ])$predictions }
o <- predict(cf)$predictions; cat("袋外 CATE > 0 的比例", mean(o > 0), " 分位数", round(quantile(o, c(.05, .25, .5, .75, .95)), 1), "\n"); q <- cut(rank(h), 4, labels = 1:4); print(round(sapply(split(s, q), function(v) c(est = mean(v), se = sd(v) / sqrt(length(v)))), 1))
