# 第 18 章：变量选择与双重稳健机器学习的模拟（卷目录下运行，8 个进程，约 2 分钟）
library(parallel)
## 1. 图 18.1–18.7：线性结构方程，大样本，比较不调整与调整
set.seed(18); N <- 2e6; r <- function() rnorm(N); est <- function(Y, A, L) c(unadj = cov(A, Y)/var(A), adj = unname(coef(lm.fit(cbind(1, A, L), Y))[2]))
out <- rbind(
 f1 = { A <- r(); Y <- r(); L <- .7*A + .7*Y + r(); c(true = 0, est(Y, A, L)) },
 f2 = { A <- r(); Y <- r(); B <- .7*A + .7*Y + r(); L <- .9*B + r(); c(true = 0, est(Y, A, L)) },
 f3 = { A <- r(); Y <- .5*A + r(); L <- .7*Y + r(); c(true = .5, est(Y, A, L)) },
 f3null = { A <- r(); Y <- r(); L <- .7*Y + r(); c(true = 0, est(Y, A, L)) },
 f4 = { A <- r(); L <- .6*A + r(); Y <- .2*A + .5*L + r(); c(true = .5, est(Y, A, L)) },
 f5 = { U <- r(); A <- .7*U + r(); L <- .9*U + .3*r(); Y <- .5*A + .7*L + r(); c(true = .5, est(Y, A, L)) },
 f6 = { U1 <- r(); U2 <- r(); L <- U1 + U2 + .3*r(); A <- .8*U1 + r(); Y <- .8*U2 + r(); c(true = 0, est(Y, A, L)) },
 f7 = { U <- r(); Z <- r(); A <- Z + .6*U + .6*r(); Y <- .5*A + .6*U + r(); c(true = .5, est(Y, A, Z)) })
print(round(out, 3)); write.csv(out, "code/data/S18_scen.csv")
NREP <- 1000
## 2. 双重稳健 + 机器学习：psi = E[Y^1]
suppressMessages(library(ranger)); p <- 5; pi0 <- function(X) plogis(ifelse(X[, 1] > 0, 0.9, -0.9) + 0.5*X[, 2]); b0 <- function(X) ifelse(X[, 1] > 0, 1, -1) + X[, 2] + X[, 3]^2
tr <- { X <- matrix(runif(4e6*4, -1, 1), ncol = 4); mean(b0(X)) }
one <- function(s, n = 1000) { set.seed(s); X <- matrix(runif(n*p, -1, 1), n); colnames(X) <- paste0("x", 1:p); A <- rbinom(n, 1, pi0(X)); Y <- b0(X) + A*0 + rnorm(n); d <- as.data.frame(X)
  fit <- function(tr, te, oob) { i1 <- tr[A[tr] == 1]; fb <- ranger(y = Y[i1], x = d[i1, ], num.trees = 200, min.node.size = 5, num.threads = 1); fp <- ranger(y = A[tr], x = d[tr, ], num.trees = 200, min.node.size = 20, num.threads = 1); list(b = predict(fb, d[te, ], num.threads = 1)$predictions, p = pmin(pmax(predict(fp, d[te, ], num.threads = 1)$predictions, .02), .98)) }
  all <- seq_len(n); f <- fit(all, all); ph <- f$b + A/f$p*(Y - f$b); g <- sample(rep(1:5, length.out = n)); b <- q <- numeric(n); for (k in 1:5) { z <- fit(which(g != k), which(g == k)); b[g == k] <- z$b; q[g == k] <- z$p }
  cf <- b + A/q*(Y - b); H <- sample(n, n/2); zz <- fit(setdiff(all, H), H); ss <- zz$b + A[H]/zz$p*(Y[H] - zz$b)
  c(crude = mean(Y[A == 1]), plug = mean(b), ipw = mean(A*Y/q)/mean(A/q), full = mean(ph), full.se = sd(ph)/sqrt(n), split = mean(ss), split.se = sd(ss)/sqrt(n/2), cross = mean(cf), cross.se = sd(cf)/sqrt(n)) }
R <- do.call(rbind, mclapply(1:NREP, one, mc.cores = 8)); cat("真值", tr, "\n"); print(round(rbind(mean = colMeans(R), sd = apply(R, 2, sd)), 3))
for (k in c("full", "split", "cross")) cat(k, "覆盖率", mean(abs(R[, k] - tr) < 1.96*R[, paste0(k, ".se")]), "\n"); write.csv(round(cbind(R, true = tr), 4), "code/data/S18_dml.csv", row.names = FALSE)
