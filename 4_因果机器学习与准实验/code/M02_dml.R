# M02：手写的交叉拟合 DML，部分线性模型（PLM）与交互模型（IRM）共用一套预测
# 学习器：lasso（glmnet）、决策树（rpart）、随机森林（ranger）、提升树（gbm）
suppressMessages({library(glmnet); library(rpart); library(ranger); library(gbm)})
fit_pred <- list(   # (训练 x, 训练 v, 预测 x, 是否二分类) -> 预测值；x 为数据框
  lasso = function(x, v, z, bin) { X <- model.matrix(~ ., x)[, -1]; Z <- model.matrix(~ ., z)[, -1]
    as.numeric(predict(cv.glmnet(X, v, family = if (bin) "binomial" else "gaussian", nfolds = 5), Z, s = "lambda.min", type = "response")) },
  tree = function(x, v, z, bin) as.numeric(predict(rpart(v ~ ., data.frame(v = v, x), minbucket = 10, cp = .001), z)),
  forest = function(x, v, z, bin) predict(ranger(v ~ ., data.frame(v = v, x), num.trees = 1000, min.node.size = 10, num.threads = NT), z)$predictions,
  boost = function(x, v, z, bin) predict(gbm(v ~ ., data.frame(v = v, x), distribution = if (bin) "bernoulli" else "gaussian",
    interaction.depth = 2, n.trees = 100, shrinkage = .1, n.cores = 1), z, n.trees = 100, type = "response"))
NT <- as.integer(Sys.getenv("NT", "1"))
# 交叉拟合：返回 l(X)=E[Y|X]、m(X)=E[D|X]、g(0,X)、g(1,X) 的折外预测。xl 为线性方法用的扩展协变量
crossfit <- function(y, d, x, xl = x, K = 5, learners = names(fit_pred)) {
  n <- length(y); f <- sample(rep_len(1:K, n)); P <- list()
  for (L in learners) { XX <- if (L == "lasso") xl else x; q <- matrix(NA, n, 4, dimnames = list(NULL, c("l", "m", "g0", "g1")))
    for (k in 1:K) { tr <- f != k; te <- !tr; F <- fit_pred[[L]]
      q[te, "l"] <- F(XX[tr, ], y[tr], XX[te, ], FALSE); q[te, "m"] <- F(XX[tr, ], d[tr], XX[te, ], TRUE)
      for (a in 0:1) q[te, paste0("g", a)] <- F(XX[tr & d == a, ], y[tr & d == a], XX[te, ], FALSE) }
    P[[L]] <- q }
  P
}
plm_dml <- function(y, d, l, m) { ry <- y - l; rd <- d - m; b <- sum(ry * rd) / sum(rd^2); e <- ry - b * rd
  c(est = b, se = sqrt(mean(rd^2 * e^2) / mean(rd^2)^2 / length(y))) }
irm_dml <- function(y, d, g0, g1, m, eps = .01) { m <- pmin(pmax(m, eps), 1 - eps); g <- ifelse(d == 1, g1, g0)
  phi <- g1 - g0 + (y - g) * (d / m - (1 - d) / (1 - m)); c(est = mean(phi), se = sd(phi) / sqrt(length(y))) }
summarise <- function(y, d, P) {
  r <- function(v, p) sqrt(mean((v - p)^2))
  A <- sapply(P, function(q) c(plm_dml(y, d, q[, "l"], q[, "m"]), rD = r(d, q[, "m"]), rY = r(y, q[, "l"])))
  gD <- function(q) ifelse(d == 1, q[, "g1"], q[, "g0"])
  B <- sapply(P, function(q) c(irm_dml(y, d, q[, "g0"], q[, "g1"], q[, "m"]), rD = r(d, q[, "m"]), rY = r(y, gD(q))))
  # 线性集成：用折外预测作自变量回归
  M <- function(v) sapply(P, function(q) q[, v]); ens <- function(v, Z) fitted(lm(v ~ Z))
  l <- ens(y, M("l")); m <- ens(d, M("m")); g0 <- cbind(1, M("g0")) %*% coef(lm(y ~ M("g0"), subset = d == 0)); g1 <- cbind(1, M("g1")) %*% coef(lm(y ~ M("g1"), subset = d == 1))
  A <- cbind(A, ensemble = c(plm_dml(y, d, l, m), rD = r(d, m), rY = r(y, l)))
  B <- cbind(B, ensemble = c(irm_dml(y, d, g0, g1, m), rD = r(d, m), rY = r(y, ifelse(d == 1, g1, g0))))
  list(PLM = A, IRM = B)
}
