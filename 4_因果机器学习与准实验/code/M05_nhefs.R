# M05：戒烟对体重变化的效应是否因人而异（NHEFS 1566 人，因果森林）
source("../common/code/prep_nhefs.R"); suppressMessages(library(grf)); set.seed(5); J <- as.integer(Sys.getenv("JOBS", "4"))
z <- nhefs.nmv; y <- z$wt82_71; w <- z$qsmk
X <- cbind(sex = z$sex, race = z$race, age = z$age, educ = z$education, si = z$smokeintensity, sy = z$smokeyrs, ex = z$exercise, act = z$active, wt = z$wt71)
cf <- causal_forest(X, y, w, num.trees = 10000, num.threads = J, seed = 1)
cat("倾向评分范围", round(range(cf$W.hat), 3), "\n"); print(average_treatment_effect(cf)); cat("CATE 估计的分位数\n"); print(round(quantile(predict(cf)$predictions, c(.05, .25, .5, .75, .95)), 2))
cat("校准检验\n"); print(test_calibration(cf))
cat("最佳线性投影\n"); print(best_linear_projection(cf, scale(X, scale = FALSE))); print(best_linear_projection(cf, cbind(si = X[, "si"] - 20)))
s <- get_scores(cf); grp <- list("全体" = rep(TRUE, nrow(X)), "男" = X[, "sex"] == 0, "女" = X[, "sex"] == 1, "25–39 岁" = X[, "age"] < 40, "40–54 岁" = X[, "age"] >= 40 & X[, "age"] < 55, "55–74 岁" = X[, "age"] >= 55,
  "每日 ≤10 支" = X[, "si"] <= 10, "每日 11–20 支" = X[, "si"] > 10 & X[, "si"] <= 20, "每日 >20 支" = X[, "si"] > 20)
G <- do.call(rbind, lapply(names(grp), function(g) { u <- s[grp[[g]]]; data.frame(g, n = length(u), est = mean(u), se = sd(u) / sqrt(length(u))) })); G$lo <- G$est - 1.96 * G$se; G$hi <- G$est + 1.96 * G$se
print(cbind(G[1:2], round(G[3:6], 2))); write.csv(G, "code/data/M05_nhefs_gate.csv", row.names = FALSE)
q <- c(1, 5, 10, 15, 20, 25, 30, 35, 40, 50, 60); Z <- matrix(apply(X, 2, median), length(q), ncol(X), TRUE, list(NULL, colnames(X))); Z[, "si"] <- q; p <- predict(cf, Z, estimate.variance = TRUE); print(round(data.frame(si = q, est = p$predictions, se = sqrt(p$variance.estimates)), 2))
# 用一半数据学排序，另一半评价（RATE）
h <- sample(nrow(X), nrow(X) / 2); a <- causal_forest(X[h, ], y[h], w[h], num.trees = 4000, num.threads = J, seed = 2); b <- causal_forest(X[-h, ], y[-h], w[-h], num.trees = 4000, num.threads = J, seed = 3)
print(rank_average_treatment_effect(b, predict(a, X[-h, ])$predictions))
write.csv(data.frame(tau = predict(cf)$predictions, si = X[, "si"], age = X[, "age"], sex = X[, "sex"]), "code/data/M05_nhefs_cate.csv", row.names = FALSE)
