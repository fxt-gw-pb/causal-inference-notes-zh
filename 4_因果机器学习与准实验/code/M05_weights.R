# M05：因果森林给各观测的权重 K(x, X_i)。401(k) 数据，两个目标家庭只有收入不同（3 万与 7 万美元），其余取中位数
suppressMessages(library(grf)); d <- read.csv("../src/ext/CML_nb/401k.csv"); d <- d[d$inc > 0, ]
v <- c("age", "inc", "educ", "fsize", "male", "marr", "twoearn", "db", "pira", "hown"); X <- as.matrix(d[v]); cf <- causal_forest(X, d$net_tfa, d$e401, num.trees = 2000, num.threads = 4, seed = 1)
Z <- matrix(apply(X, 2, median), 2, length(v), TRUE, list(NULL, v)); Z[, "inc"] <- c(3e4, 7e4); print(Z); W <- as.matrix(get_forest_weights(cf, Z)); cat("权重之和", rowSums(W), " 有效样本量", 1 / rowSums(W^2), " 非零个数", rowSums(W > 0), "\n")
for (i in 1:2) cat("目标", Z[i, "inc"], "：加权的收入 10%–90% 分位", round(Hmisc::wtd.quantile(X[, "inc"], W[i, ] * 1e6, c(.1, .9))), "；年龄", Hmisc::wtd.quantile(X[, "age"], W[i, ] * 1e6, c(.1, .9)), "\n")
cat("全体收入 10%–90%", quantile(X[, "inc"], c(.1, .9)), " 年龄", quantile(X[, "age"], c(.1, .9)), "\n")
write.csv(data.frame(inc = X[, "inc"], age = X[, "age"], w1 = W[1, ], w2 = W[2, ]), "code/data/M05_weights.csv", row.names = FALSE)
