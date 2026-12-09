# M02：偏倚的两个来源（真值 beta = 0.5；n = 500，p = 20；随机森林学习多余函数）
# A. 正则化偏倚：朴素估计（反复在 g 与 beta 之间迭代，解 E[(Y - bD - g(X))D] = 0）与正交估计，都用交叉拟合
# B. 过拟合偏倚：正交估计，用全样本拟合与用交叉拟合；预测 Y 的森林长到叶结点只剩 1 人且不作自助抽样，过拟合较重
library(ranger); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(925)
n <- 500; p <- 20; B <- as.integer(Sys.getenv("B", "1000")); beta <- .5; C <- chol(.7^abs(outer(1:p, 1:p, "-")))
rf <- function(X, v, Z, deep = FALSE) predict(ranger(x = X, y = v, num.trees = 300, min.node.size = if (deep) 1 else 5,
  mtry = if (deep) 10 else NULL, replace = FALSE, sample.fraction = if (deep) .9 else .632, num.threads = 1), Z)$predictions
one <- function(i) {
  X <- matrix(rnorm(n * p), n) %*% C; colnames(X) <- paste0("x", 1:p); ex <- plogis
  m0 <- X[, 1] + .25 * ex(X[, 3]); g0 <- 2 * ex(X[, 1]) + .5 * X[, 3]; D <- m0 + rnorm(n); Y <- beta * D + g0 + rnorm(n)
  f <- sample(rep_len(1:5, n)); cf <- function(v, deep = FALSE) { o <- numeric(n); for (k in 1:5) o[f == k] <- rf(X[f != k, ], v[f != k], X[f == k, ], deep); o }
  ci <- function(b, s) c(b - beta, abs(b - beta) <= 1.96 * s)
  orth <- function(l, m) { a <- Y - l; b <- D - m; h <- sum(a * b) / sum(b^2); e <- a - h * b; ci(h, sqrt(sum(b^2 * e^2)) / sum(b^2)) }
  b <- sum(D * Y) / sum(D^2); for (it in 1:15) { g <- cf(Y - b * D); b <- sum(D * (Y - g)) / sum(D^2) }; e <- Y - g - b * D
  m <- cf(D)
  c(ci(b, sqrt(sum(D^2 * e^2)) / sum(D^2)), orth(cf(Y), m), orth(rf(X, Y, X, TRUE), rf(X, D, X)), orth(cf(Y, TRUE), m))
}
R <- do.call(rbind, mclapply(1:B, one, mc.cores = as.integer(Sys.getenv("JOBS", "4"))))
E <- R[, c(1, 3, 5, 7)]; V <- R[, c(2, 4, 6, 8)]; colnames(E) <- c("naive_cf", "orth_cf", "deep_full", "deep_cf")
print(round(rbind(bias = colMeans(E), sd = apply(E, 2, sd), cover = colMeans(V)), 3)); write.csv(E, "code/data/M02_sim.csv", row.names = FALSE)
