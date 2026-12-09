# Q01：(1) 交错采用时双向固定效应回归的负权重；(2) Wager 式 (13.23) 的重复模拟：DID 与合成双重差分
suppressMessages(library(quadprog)); set.seed(1310)
# 1 三组各 1 个单元，10 期：早（第 2 期起）、晚（第 8 期起）、从不。效应随时间增大，处处为正；平行趋势成立，没有误差
g <- expand.grid(t = 1:10, i = 1:3); S <- c(2, 8, Inf); g$W <- as.integer(g$t >= S[g$i]); run <- function(sl) { g$y0 <- c(1, 2, 3)[g$i] + .2 * g$t; g$eff <- ifelse(g$W == 1, sl * (g$t - S[g$i] + 1), 0); g$y <- g$y0 + g$eff
  r <- residuals(lm(W ~ factor(i) + factor(t), g)); g$w <- r / sum(r^2); tw <- coef(lm(y ~ factor(i) + factor(t) + W, g))["W"]; a0 <- lm(y ~ factor(i) + factor(t), g[g$W == 0, ]); im <- mean(g$y[g$W == 1] - predict(a0, g[g$W == 1, ])); list(g = g, tw = tw, sumw = sum(g$w * g$eff), imp = im, att = mean(g$eff[g$W == 1])) }
a <- run(.5); cat("有从不处理组：TWFE", a$tw, " 权重之和复算", a$sumw, " 插补法", a$imp, " 真实 ATT", a$att, "\n"); print(round(xtabs(w ~ i + t, a$g), 3)); write.csv(a$g, "code/data/Q01_twfe.csv", row.names = FALSE)
# 去掉从不处理组：只有早、晚两组
h <- a$g[a$g$i != 3, ]; cat("只有早、晚两组：TWFE", coef(lm(y ~ factor(i) + factor(t) + W, h))["W"], " 真实 ATT", mean(h$eff[h$W == 1]), "\n"); r <- residuals(lm(W ~ factor(i) + factor(t), h)); h$w <- r / sum(r^2); print(round(xtabs(w ~ i + t, h), 3)); write.csv(h, "code/data/Q01_twfe2.csv", row.names = FALSE)
# 2 DID 与 SDID（式 13.7、13.20、13.21）
n <- 50; T <- 20; H <- 10; tr <- -mean((1:10) / 10)
sim <- function() { al <- rnorm(n); be <- rnorm(n); D <- rbinom(n, 1, 1 / (1 + exp(1 - be))); if (sum(D) < 2 || sum(1 - D) < 5) return(NULL); list(D = D, Y = al + outer(be, 1:T) / 10 - outer(D, pmax(1:T - H, 0)) / 10 + matrix(rnorm(n * T, 0, .1), n)) }
est <- function(s) { D <- s$D; Y <- s$Y; y1 <- colMeans(Y[D == 1, ]); C <- t(Y[D == 0, ]); n0 <- ncol(C); d <- function(y) mean(y[(H + 1):T]) - mean(y[1:H]); A <- sweep(C[1:H, ], 2, colMeans(C[1:H, ])); b <- y1[1:H] - mean(y1[1:H])   # 减去各自的基线均值，等价于求出 alpha
  w <- solve.QP(crossprod(A) + diag(1e-6, n0), crossprod(A, b), cbind(1, diag(n0)), c(1, rep(0, n0)), meq = 1)$solution; w[w < 1e-8] <- 0; list(did = d(y1) - d(rowMeans(C)), sdid = d(y1) - d(drop(C %*% w)), w = w, y1 = y1, y0 = rowMeans(C), ys = drop(C %*% w)) }
R <- t(sapply(1:2000, function(i) { e <- NULL; while (is.null(e)) e <- sim(); e <- est(e); c(e$did, e$sdid, sum(e$w > 1e-3)) })); colnames(R) <- c("did", "sdid", "k"); cat("真实 SATT", tr, "\n"); print(rbind(mean = colMeans(R), sd = apply(R, 2, sd), rmse = sqrt(colMeans((R - tr)^2)))); cat("估计为正的比例", colMeans(R[, 1:2] > 0), "\n"); write.csv(R, "code/data/Q01_sdid.csv", row.names = FALSE)
