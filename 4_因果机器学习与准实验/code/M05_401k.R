# M05：401(k) 资格效应的异质性（CML 图 14.1–14.4）
source("code/M02_dml.R"); suppressMessages({library(grf); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(14)
J <- as.integer(Sys.getenv("JOBS", "4")); d0 <- read.csv("../src/ext/CML_nb/401k.csv"); d0 <- d0[d0$inc > 0, ]
v <- c("age", "inc", "educ", "fsize", "male", "marr", "twoearn", "db", "pira", "hown"); x <- d0[v]; y <- d0$net_tfa; d <- d0$e401; n <- nrow(x); cat("n =", n, "\n")
# 正交信号：5 折交叉拟合的随机森林，重复分折 20 次取平均
S <- mclapply(1:20, function(i) { q <- crossfit(y, d, x, learners = "forest")$forest; m <- pmin(pmax(q[, "m"], .01), .99)
  q[, "g1"] - q[, "g0"] + (y - ifelse(d == 1, q[, "g1"], q[, "g0"])) * (d / m - (1 - d) / (1 - m)) }, mc.cores = J)
phi <- Reduce(`+`, S) / length(S); cat("ATE", mean(phi), " SE", sd(phi) / sqrt(n), "\n")
crit <- function(V, B = 1e5) { C <- cov2cor(V); e <- eigen(C, TRUE); A <- e$vectors %*% diag(sqrt(pmax(e$values, 0))); quantile(apply(abs(A %*% matrix(rnorm(nrow(C) * B), nrow(C))), 2, max), .95) }
hc <- function(P, r) { G <- solve(crossprod(P)); G %*% crossprod(P * r) %*% G }
# 1. 收入五分组的 GATE
g <- cut(x$inc, quantile(x$inc, 0:5 / 5), include.lowest = TRUE, labels = FALSE); P <- sapply(1:5, function(k) as.numeric(g == k)); b <- colSums(P * phi) / colSums(P)
V <- hc(P, phi - P %*% b |> as.numeric()); se <- sqrt(diag(V)); cv <- crit(V); cat("GATE 同时临界值", cv, "\n")
G <- data.frame(g = 1:5, n = colSums(P), est = b, se = se, lo = b - 1.96 * se, hi = b + 1.96 * se, slo = b - cv * se, shi = b + cv * se); print(round(G)); write.csv(G, "code/data/M05_gate.csv", row.names = FALSE)
# 2. 对数收入的多项式，次数由留一交叉验证选
l <- log(x$inc); cvs <- sapply(1:6, function(k) { f <- lm(phi ~ poly(l, k)); mean((resid(f) / (1 - hatvalues(f)))^2) }); k <- which.min(cvs); cat("多项式次数", k, " LOOCV", round(cvs / min(cvs), 5), "\n")
for (deg in unique(c(k, 3))) { po <- poly(l, deg); P <- cbind(1, po); f <- lm.fit(P, phi); V <- hc(P, f$residuals); gr <- seq(quantile(l, .05), quantile(l, .95), length.out = 60); Q <- cbind(1, predict(po, gr))
  W <- Q %*% V %*% t(Q); s <- sqrt(diag(W)); e <- as.numeric(Q %*% f$coefficients); cv <- crit(W, 2e4); cat("次数", deg, "同时临界值", cv, "\n")
  write.csv(data.frame(inc = exp(gr), est = e, lo = e - 1.96 * s, hi = e + 1.96 * s, slo = e - cv * s, shi = e + cv * s), sprintf("code/data/M05_poly%d.csv", deg), row.names = FALSE) }
write.csv(data.frame(k), "code/data/M05_poly_k.csv", row.names = FALSE)
# 3. 因果森林与双重稳健森林：其余协变量取中位数，90% 区间（与书中图 14.3、14.4 相同）
X <- as.matrix(x); cf <- causal_forest(X, y, d, num.trees = 4000, num.threads = J, seed = 1); rf <- regression_forest(X, phi, num.trees = 4000, num.threads = J, seed = 1)
q <- unique(quantile(x$inc, seq(0, 1, .05))); Z <- matrix(apply(X, 2, median), length(q), ncol(X), TRUE, list(NULL, v)); Z[, "inc"] <- q
fr <- function(f, nm) { p <- predict(f, Z, estimate.variance = TRUE); s <- sqrt(p$variance.estimates); data.frame(method = nm, inc = q, est = p$predictions, lo = p$predictions - 1.645 * s, hi = p$predictions + 1.645 * s) }
F <- rbind(fr(cf, "cf"), fr(rf, "drf")); print(cbind(F[1:2], round(F[3:5]))); write.csv(F, "code/data/M05_forest.csv", row.names = FALSE)
print(average_treatment_effect(cf)); print(average_treatment_effect(cf, target.sample = "overlap")); print(test_calibration(cf)); print(round(sort(setNames(variable_importance(cf)[, 1], v), TRUE), 3))
