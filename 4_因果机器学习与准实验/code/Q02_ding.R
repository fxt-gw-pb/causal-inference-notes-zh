# Q02：复现 Ding 第 20、24 章的断点回归结果（数据：Harvard Dataverse doi:10.7910/DVN/ZX3VEV）
suppressMessages({library(rdrobust); library(car)}); D <- "../src/ext/Q02/data/"; p <- function(f) print(round(cbind(f$coef, f$se, f$ci), 4)); bw <- function(f) cat("带宽 h =", round(f$bws[1, ], 3), " b =", round(f$bws[2, ], 3), " 有效样本", f$N_h, "\n")
h <- read.csv(paste0(D, "house.csv"))[, -1]; a <- suppressWarnings(rdrobust(h$y, h$x)); cat("Lee：n =", nrow(h), "\n"); p(a); bw(a)
r <- read.csv(paste0(D, "indianroad.csv")); r$runv <- r$left + r$right; b <- suppressWarnings(with(r, rdrobust(occupation_index_andrsn, runv, c = 0, fuzzy = r2012))); cat("印度公路：n =", nrow(r), "\n"); print(table(Z = r$t, D = r$r2012)); p(b); bw(b)
i <- read.csv(paste0(D, "italy.csv")); c1 <- suppressWarnings(with(i, rdrobust(outcome, rv0, c = 0, fuzzy = D))); cat("意大利助学金：n =", nrow(i), "\n"); print(table(Z = i$Z, D = i$D)); p(c1); bw(c1)
m <- read.csv(paste0(D, "mlda.csv")); cat("饮酒年龄：\n"); str(m)
# 图 20.5：h = 1 处的跳升；例 20.3：external 与其余六项之和
for (b in c(.99, 1)) { f <- lm(y ~ I(x >= 0) * x, h, subset = abs(x) <= b); cat("h =", b, " 估计", round(coef(f)[2], 3), " n =", nobs(f), "\n") }; cat("得票差为 ±1 的记录", sum(abs(h$x) == 1), "\n")
m <- m[complete.cases(m), ]; d <- rowSums(m[, c("homicide", "suicide", "mva", "alcohol", "drugs", "externalother")]) - m$external; cat("六项之和 - external：均值", round(mean(d), 2), " 范围", round(range(d), 2), "\n")
# 图 24.2、24.3：各带宽的 TSLS（HC2 标准误，区间为估计 ± 1.96 倍标准误）
tsls <- function(y, D, Z, x, h) { k <- abs(x) <= h; y <- y[k]; D <- D[k]; Z <- Z[k]; L <- pmin(x[k], 0); R <- pmax(x[k], 0); Dh <- fitted(lm(D ~ Z + L + R)); f <- lm(y ~ Dh + L + R); f$residuals <- as.vector(y - cbind(1, D, L, R) %*% coef(f)); c(h = h, est = unname(coef(f)[2]), se = sqrt(hccm(f, type = "hc2")[2, 2])) }
sm <- function(T, nm) { T <- as.data.frame(T); s <- abs(T$est / T$se) > 1.96; cat(nm, "：带宽", nrow(T), "个，区间不含 0 的", sum(s), "个；估计范围", round(range(T$est), 3), "\n  不含 0 的 h：", round(T$h[s], 2), "\n") }
sm(t(sapply(seq(10, 80, 1), function(b) tsls(r$occupation_index_andrsn, r$r2012, r$t, r$runv, b))), "印度公路"); sm(t(sapply(seq(.1, 1, .01), function(b) tsls(i$outcome, i$D, i$Z, i$rv0, b))), "意大利助学金")
cat("rv0 = 0 的人数", sum(i$rv0 == 0), "；Z 与 I(rv0 >= 0) 不一致的人数", sum(i$Z != (i$rv0 >= 0)), "；没有资格却得到助学金的人数", sum(i$D == 1 & i$Z == 0), "\n"); g <- sapply(c("D", "outcome"), function(v) coef(lm(i[[v]] ~ Z + pmin(rv0, 0) + pmax(rv0, 0), i))[2]); cat("h = 1 的两个跳跃", round(g, 4), " 比值", round(g[2] / g[1], 4), "\n"); print(names(i))
