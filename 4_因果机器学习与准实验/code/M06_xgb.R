# M06：核对 CML 图 15.3–15.6。学习器参数取自书的官方代码 T/myxgb.py：深度 2，步长 0.05，自定义的加权平方损失，初始预测值 0.5，
# min_child_weight = 20（每个叶结点的权重之和至少为 20）。比较它取 20 与取 2 时各学习器的误差
suppressMessages({library(xgboost); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(156); N <- 500; REP <- as.integer(Sys.getenv("REP", "100")); J <- as.integer(Sys.getenv("JOBS", "4"))
IV <- function(z) z >= .5 & z <= .8   # 图中 CATE 非零的区间是 [0.5, 0.8]，正文写作 [0.6, 0.8]
xb <- function(x, y, w = rep(1, length(y)), mcw = 20, b0 = .5) { n <- length(y); v <- sample(n, round(.2 * n)); tr <- setdiff(1:n, v); D <- function(i) xgb.DMatrix(matrix(x[i]), label = y[i], weight = w[i])
  ob <- function(p, d) { w <- getinfo(d, "weight"); list(grad = w * (p - getinfo(d, "label")), hess = w) }; ev <- function(p, d) list(metric = "wr", value = sqrt(mean(getinfo(d, "weight") * (p - getinfo(d, "label"))^2)))
  f <- xgb.train(xgb.params(max_depth = 2, learning_rate = .05, min_child_weight = mcw, reg_lambda = 0, base_score = b0, nthread = 1), D(tr), nrounds = 500, evals = list(val = D(v)), objective = ob, custom_metric = ev, maximize = FALSE, early_stopping_rounds = 5, verbose = 0)
  function(z) as.numeric(predict(f, matrix(z))) }
gen <- function(j) { z <- runif(N); d <- rbinom(N, 1, c(.05, .05, .95)[j]); t <- if (j == 1) rep(.5, N) else .5 * IV(z); list(z = z, d = d, y = t * d + (if (j == 1) .3 * (z >= .6 & z <= .8) else .1) + rnorm(N, 0, .05)) }
tt <- (1:500 - .5) / 500; m <- function(e, t) mean((e - t)^2); flat <- function(e) diff(range(e)) < 1e-6
one <- function(j, k) { o <- gen(j); z <- o$z; y <- o$y; d <- o$d; a <- d == 1; if (min(sum(a), sum(!a)) < 10) return(NULL); mu <- c(.05, .05, .95)[j]; tr <- if (j == 1) rep(.5, 500) else .5 * IV(tt)   # 倾向评分用真值（常数）
  gC <- xb(z[!a], y[!a], mcw = k); gT <- xb(z[a], y[a], mcw = k); h <- mu * gT(z) + (1 - mu) * gC(z); H <- d / mu - (1 - d) / (1 - mu)
  R <- xb(z, (y - h) / (d - mu), (d - mu)^2, k)(tt); DR <- xb(z, H * (y - ifelse(a, gT(z), gC(z))) + gT(z) - gC(z), mcw = k)(tt)
  s <- sample(1e6, 1); wT <- (1 - mu)^2 / mu; wC <- mu^2 / (1 - mu)
  f <- function(w1, w0, k1, k0) { set.seed(s); p <- xb(z[a], (y - gC(z))[a], rep(w1, sum(a)), k1)(tt); q <- xb(z[!a], (gT(z) - y)[!a], rep(w0, sum(!a)), k0)(tt); p * (1 - mu) + q * mu }
  X <- f(1, 1, k, k); DAX <- f(wT, wC, k, k); X2 <- f(1, 1, k / wT, k / wC)      # X2：不加权，只把叶结点的下限同比例改小
  c(T = m(gT(tt) - gC(tt), tr), X = m(X, tr), DAX = m(DAX, tr), X2 = m(X2, tr), DR = m(DR, tr), R = m(R, tr), gT常数 = flat(gT(tt)), gC常数 = flat(gC(tt)), R常数 = flat(R), R均值 = mean(R), DAX与X2之差 = max(abs(DAX - X2))) }
for (k in c(20, 2)) for (j in 1:3) { r <- do.call(rbind, mclapply(1:REP, function(i) one(j, k), mc.cores = J)); cat("\nmin_child_weight =", k, " DGP", j, " 重复", nrow(r), "\n误差中位数：\n"); print(round(apply(r[, 1:6], 2, median), 4)); cat("恒为常数的比例等：\n"); print(round(colMeans(r[, 7:10]), 3)); cat("DAX 与 X2 预测值的最大差：", format(max(r[, 11]), digits = 2), "\n") }
