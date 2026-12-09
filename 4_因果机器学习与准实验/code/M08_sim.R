# M08：策略学习的模拟。tau(x) = 0.4 + x1 - 1.2 x2^2；倾向评分 plogis(0.8 x1)；策略类 = 只用 x1、x2 的深度 2 决策树
suppressMessages({library(grf); library(policytree); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(530); J <- as.integer(Sys.getenv("JOBS", "4")); REP <- as.integer(Sys.getenv("REP", "200"))
tau <- function(X) .4 + X[, 1] - 1.2 * X[, 2]^2; e <- function(X) plogis(.8 * X[, 1]); S <- 2
XT <- matrix(runif(2e5 * 5, -1, 1), ncol = 5); tT <- tau(XT); ben <- function(p) mean(p * tT)                      # 收益 Delta(pi) = E[pi tau]
IP <- 1:20000   # 代入法只在前 2 万点上评价，节省时间
# 总体上的最优策略：不受限制；线性规则；深度 2 树（在网格上求）
opt <- mean(pmax(tT, 0)); G <- as.matrix(expand.grid(x1 = seq(-.99, .99, .02), x2 = seq(-.99, .99, .02))); tG <- tau(G)
lin <- expand.grid(th = seq(0, 2 * pi, length = 181), c = seq(-1.2, 1.2, .02)); v <- mapply(function(th, c) mean((cos(th) * G[, 1] + sin(th) * G[, 2] > c) * tG), lin$th, lin$c); L <- lin[which.max(v), ]
TR <- policy_tree(G, cbind(0, tG), depth = 2); pT <- predict(TR, XT[, 1:2]) - 1; bT <- ben(pT); bL <- ben(cos(L$th) * XT[, 1] + sin(L$th) * XT[, 2] > L$c)
cat("收益：全部处理", mean(tT), " 不受限制", opt, " 线性", bL, " 深度2树", bT, "\n线性规则 th =", L$th, "c =", L$c, "\n"); print(TR)
one <- function(i, n) { X <- matrix(runif(n * 5, -1, 1), ncol = 5); t <- tau(X); w <- rbinom(n, 1, e(X)); y <- X[, 1] + X[, 2] + w * t + S * rnorm(n)
  cf <- causal_forest(X, y, w, num.trees = 1000, num.threads = 1); dr <- double_robust_scores(cf); ip <- cbind((1 - w) * y / (1 - e(X)), w * y / e(X)); st <- max(1, n %/% 500)
  f <- function(sc) { p <- policy_tree(X[, 1:2], sc, depth = 2, split.step = st); list(ben(predict(p, XT[, 1:2]) - 1), predict(p, X[, 1:2]) - 1) }
  a <- f(dr); b <- f(ip); sc <- dr[, 2] - dr[, 1]; ps <- as.numeric(t > 0)
  c(n = n, aipw = bT - a[[1]], ipw = bT - b[[1]], plug = mean(pmax(tT[IP], 0)) - mean((predict(cf, XT[IP, ], num.threads = 1)$predictions > 0) * tT[IP]), ate = opt - ben(rep(as.numeric(mean(sc) > 0), nrow(XT))),
    est_in = mean((a[[2]]) * sc), true_in = a[[1]], acc_opt = mean((sc > 0) == ps), acc_hat = mean((sc > 0) == a[[2]])) }
R <- do.call(rbind, lapply(c(250, 500, 1000, 2000, 4000, 8000), function(n) { r <- mclapply(1:REP, function(i) tryCatch(one(i, n), error = function(e) conditionMessage(e)), mc.cores = J); ok <- sapply(r, is.numeric); if (!all(ok)) print(unique(unlist(r[!ok]))); as.data.frame(do.call(rbind, r[ok])) }))
write.csv(R, "code/data/M08_sim.csv", row.names = FALSE); print(round(aggregate(. ~ n, R, mean), 4)); print(round(aggregate(. ~ n, R, function(x) sd(x) / sqrt(length(x))), 4))
saveRDS(list(L = L, tree = TR), "code/data/M08_pop.rds"); P <- predict(TR, G) - 1; write.csv(data.frame(G, tau = round(tG, 4), tree = P, lin = as.integer(cos(L$th) * G[, 1] + sin(L$th) * G[, 2] > L$c)), "code/data/M08_grid.csv", row.names = FALSE)
