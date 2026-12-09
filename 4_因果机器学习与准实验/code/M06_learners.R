# M06：CML 例 15.1.1 的三种数据生成模型，n = 500，重复多次。回归都用 boosting（gbm），多余函数 5 折交叉拟合
suppressMessages({library(gbm); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(151); J <- as.integer(Sys.getenv("JOBS", "4")); REP <- as.integer(Sys.getenv("REP", "200")); N <- 500
dgp <- list(list(mu = .05, g = function(z) .3 * (z >= .6 & z <= .8), t = function(z) rep(.5, length(z))), list(mu = .05, g = function(z) rep(.1, length(z)), t = function(z) .5 * (z >= .6 & z <= .8)))
dgp[[3]] <- modifyList(dgp[[2]], list(mu = .95))
fit <- function(x, y, w = rep(1, length(y)), bin = FALSE) { n <- length(y); if (n < 8 || sd(y) == 0) { m <- weighted.mean(y, w); return(function(z) rep(m, length(z))) }   # boosting，树的棵数由 5 折交叉验证选；样本太小时取平均
  d <- data.frame(y = y, x = x); mo <- max(2, min(10, floor(n / 20))); G <- c(5, 10, 20, 40, 80, 150); b <- function(d, w) gbm(y ~ x, if (bin) "bernoulli" else "gaussian", d, weights = w, n.trees = 150, interaction.depth = 2, shrinkage = .1, n.minobsinnode = mo, bag.fraction = 1, n.cores = 1)
  pr <- function(f, x, k) as.matrix(predict(f, data.frame(x = x), n.trees = k, type = "response")); k <- sample(rep_len(1:5, n)); e <- matrix(0, 5, 6)
  for (i in 1:5) { f <- tryCatch(b(d[k != i, ], w[k != i]), error = function(e) NULL); if (is.null(f)) { m <- weighted.mean(y, w); return(function(z) rep(m, length(z))) }; e[i, ] <- colSums(w[k == i] * (y[k == i] - pr(f, x[k == i], G))^2) }
  if (min(colSums(e)) > sum(w * (y - weighted.mean(y, w))^2)) { m <- weighted.mean(y, w); return(function(z) rep(m, length(z))) }
  K <- G[which.min(colSums(e))]; f <- b(d, w); function(z) as.numeric(pr(f, z, K)) }
one <- function(g) { z <- runif(N); d <- rbinom(N, 1, g$mu); if (min(sum(d), sum(1 - d)) < 10) return(NULL); y <- g$t(z) * d + g$g(z) + rnorm(N, 0, .05); t <- (1:400 - .5) / 400; k <- numeric(N); for (a in 0:1) k[d == a] <- sample(rep_len(1:5, sum(d == a)))
  # 折外的 g^C、g^T、h、mu
  q <- matrix(0, N, 4); for (i in 1:5) { tr <- k != i; te <- !tr; q[te, 1] <- fit(z[tr & d == 0], y[tr & d == 0])(z[te]); q[te, 2] <- fit(z[tr & d == 1], y[tr & d == 1])(z[te]); q[te, 3] <- fit(z[tr], y[tr])(z[te]); q[te, 4] <- fit(z[tr], d[tr], bin = TRUE)(z[te]) }
  gC <- q[, 1]; gT <- q[, 2]; h <- q[, 3]; m <- pmin(pmax(q[, 4], .01), .99); H <- d / m - (1 - d) / (1 - m)
  # S：处理与协变量放在同一个模型中
  s <- gbm(y ~ z + d, "gaussian", data.frame(y, z, d), n.trees = 100, interaction.depth = 2, shrinkage = .1, n.minobsinnode = 10, bag.fraction = 1, n.cores = 1); S <- predict(s, data.frame(z = t, d = 1), n.trees = 100) - predict(s, data.frame(z = t, d = 0), n.trees = 100)
  Tl <- fit(z[d == 1], y[d == 1])(t) - fit(z[d == 0], y[d == 0])(t)
  a <- d == 1; w1 <- (1 - m)^2 / m; w0 <- m^2 / (1 - m)
  dT <- fit(z[a], (y - gC)[a]); dC <- fit(z[!a], (gT - y)[!a]); dTa <- fit(z[a], (y - gC)[a], w1[a]); dCa <- fit(z[!a], (gT - y)[!a], w0[!a]); mt <- pmin(pmax(fit(z, d, bin = TRUE)(t), .01), .99)
  X <- dT(t) * (1 - mt) + dC(t) * mt
  DR <- fit(z, H * (y - ifelse(a, gT, gC)) + gT - gC)(t); R <- fit(z, (y - h) / (d - m), (d - m)^2)(t)
  # 用 X-learner 的结局模型作 DR 校正
  xC <- (1 - m) * gC + m * (gT - dC(z)); xT <- (1 - m) * (gC + dT(z)) + m * gT; DRX <- fit(z, H * (y - ifelse(a, xT, xC)) + xT - xC)(t)
  E <- cbind(S = S, T = Tl, X = X, DR = DR, R = R, DRX = DRX, CATT = dT(t), CATC = dC(t)); list(mse = colMeans((E - g$t(t))^2), curve = data.frame(z = t, true = g$t(t), E)) }
L <- NULL; for (j in 1:3) { r <- mclapply(1:REP, function(i) tryCatch(one(dgp[[j]]), error = function(e) conditionMessage(e)), mc.cores = J); ok <- sapply(r, is.list); cat("DGP", j, "有效重复", sum(ok), if (any(sapply(r, is.character))) unique(unlist(r[sapply(r, is.character)])), "\n")
  M <- t(sapply(r[ok], `[[`, "mse")); print(round(rbind(中位数 = apply(M, 2, median), 平均 = colMeans(M), RMSE = sqrt(colMeans(M))), 4)); L <- rbind(L, data.frame(dgp = j, M)); if (j < 4) write.csv(r[[which(ok)[1]]]$curve, sprintf("code/data/M06_curve%d.csv", j), row.names = FALSE) }
write.csv(L, "code/data/M06_mse.csv", row.names = FALSE)
