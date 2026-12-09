# 第 17 章：程序 17.1–17.5 的最短复现（卷目录下运行；自助法用 8 个进程，约 3 分钟）
source("../common/code/prep_nhefs.R"); library(survival); library(parallel); n <- nhefs
n$t <- ifelse(n$death == 0, 120, (n$yrdth - 83)*12 + n$modth)
## 17.1 Kaplan–Meier
print(table(n$death, n$qsmk)); s <- survfit(Surv(t, death) ~ qsmk, n); print(summary(s, times = 120)$surv); print(survdiff(Surv(t, death) ~ qsmk, n)$pvalue); cat("HR(Cox):", exp(coef(coxph(Surv(t, death) ~ qsmk, n))), "\n")
## 人-时数据
long <- function(d) { i <- rep(seq_len(nrow(d)), d$t); x <- d[i, ]; x$time <- sequence(d$t) - 1; x$event <- as.integer(x$death == 1 & x$time == x$t - 1); x }
P <- long(n); cat("人-月:", nrow(P), " 死亡:", sum(P$event), "\n"); P$id <- rep(seq_len(nrow(n)), n$t)
haz <- event ~ qsmk * (time + I(time^2)); g <- expand.grid(time = 0:119, qsmk = 0:1)
curve2 <- function(m) { h <- predict(m, g, type = "response"); cbind(cumprod(1 - h[1:120]), cumprod(1 - h[121:240])) }
C1 <- curve2(glm(haz, binomial, P)); cat("17.2:", C1[120, ], "\n")
## 17.3 IP 加权
L <- ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2)
psw <- function(d) { p <- fitted(glm(update(L, qsmk ~ .), binomial, d)); q <- mean(d$qsmk); ifelse(d$qsmk == 1, q/p, (1-q)/(1-p)) }
sw <- psw(n); print(summary(sw)); P$sw <- sw[P$id]; C2 <- suppressWarnings(curve2(glm(haz, binomial, P, weights = sw))); d2 <- C2[, 2] - C2[, 1]; cat("17.3:", C2[120, ], "最大差", min(d2), which.min(d2), "\n")
## 17.4 参数 g 公式；官方程序还含 smkintensity82_71
gf <- function(extra = NULL, d = n, Pd = P) { f <- update(L, paste("event ~ qsmk*(time + I(time^2)) +", paste(c(".", extra), collapse = "+"))); m <- glm(f, binomial, Pd); Z <- model.matrix(update(L, paste("~", paste(c(".", extra), collapse = "+"))), d); b <- coef(m); tt <- 0:119
  lp <- drop(Z[, -1] %*% b[colnames(Z)[-1]]); sapply(0:1, function(a) { bt <- b["(Intercept)"] + a*b["qsmk"] + (b["time"] + a*b["qsmk:time"])*tt + (b["I(time^2)"] + a*b["qsmk:I(time^2)"])*tt^2; H <- plogis(outer(lp, bt, "+")); colMeans(t(apply(1 - H, 1, cumprod))) }) }
C3 <- gf(); C3o <- gf("smkintensity82_71"); for (C in list(C3, C3o)) { d3 <- C[, 2] - C[, 1]; cat("17.4:", C[120, ], "差", d3[120], "最大差", min(d3), which.min(d3), "\n") }
## 自助法
set.seed(17); seeds <- sample(1e6, 300)
B <- mclapply(seeds, function(z) { set.seed(z); d <- n[sample(nrow(n), replace = TRUE), ]; x <- long(d); x$id <- rep(seq_len(nrow(d)), d$t); w <- psw(d); x$sw <- w[x$id]; a <- suppressWarnings(curve2(glm(haz, binomial, x, weights = sw))); b <- gf(NULL, d, x); list(a[, 2] - a[, 1], b[, 2] - b[, 1], a, b) }, mc.cores = 8)
ci <- function(j, e) { M <- sapply(B, `[[`, j); s <- apply(M, 1, sd); cbind(e - 1.96*s, e + 1.96*s) }; c2 <- ci(1, d2); d3 <- C3[, 2] - C3[, 1]; c3 <- ci(2, d3)
cat("IPW 120 月差", d2[120], c2[120, ], "最大差处", d2[which.min(d2)], c2[which.min(d2), ], "\n"); cat("g公式 120 月差", d3[120], c3[120, ], "最大差处", d3[which.min(d3)], c3[which.min(d3), ], "\n")
km <- sapply(0:1, function(a) { f <- survfit(Surv(t, death) ~ 1, n[n$qsmk == a, ]); summary(f, times = 1:120, extend = TRUE)$surv })
write.csv(data.frame(k = 1:120, km0 = km[, 1], km1 = km[, 2], p0 = C1[, 1], p1 = C1[, 2], ip0 = C2[, 1], ip1 = C2[, 2], g0 = C3[, 1], g1 = C3[, 2], lo2 = c2[, 1], hi2 = c2[, 2], lo3 = c3[, 1], hi3 = c3[, 2]), "code/data/S17_curves.csv", row.names = FALSE)
## 危险率（按年合并）与危险率比
P$yr <- P$time %/% 12 + 1; H <- aggregate(event ~ yr + qsmk, P, function(x) c(d = sum(x), n = length(x))); H <- cbind(H[, 1:2], H$event); print(H); write.csv(H, "code/data/S17_hazard.csv", row.names = FALSE)
h <- predict(glm(haz, binomial, P), g, type = "response"); cat("HR 于 1,30,60,90,120 月:", round((h[121:240]/h[1:120])[c(1, 30, 60, 90, 120)], 2), "\n"); cat("IPW HR:", {h <- suppressWarnings(predict(glm(haz, binomial, P, weights = sw), g, type = "response")); round((h[121:240]/h[1:120])[c(1, 30, 60, 90, 120)], 2)}, "\n")
cat("IPW Cox:", exp(coef(coxph(Surv(t, death) ~ qsmk, n, weights = sw))), "\n")
P120 <- subset(P, time == 119); print(table(P120$qsmk, P120$event))
## 17.5 结构嵌套 AFT
n$pq <- fitted(glm(update(L, qsmk ~ .), binomial, n)); dd <- subset(n, death == 1)
ef <- function(psi) { D <- if (psi >= 0) dd$qsmk == 0 | psi <= log(120/dd$t) else dd$qsmk == 1 | psi > log(dd$t/120); u <- D*(dd$qsmk - dd$pq); sum(u)^2/sum((u - mean(u))^2) }
gr <- seq(-0.6, 0.8, 0.001); e <- sapply(gr, ef); cat("psi:", optimize(ef, c(-0.2, 0.2))$minimum, " 网格最小", range(gr[e < min(e) + 1e-9]), " CI", range(gr[e < 3.84]), "\n"); write.csv(data.frame(psi = gr, chi = e), "code/data/S17_aft.csv", row.names = FALSE); print(gr[c(which(diff(sign(e - 3.84)) != 0))])
