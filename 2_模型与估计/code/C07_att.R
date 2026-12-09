# 配套 C07（Ding 第 13、15 章）：各种目标总体的效应、LaLonde 数据的匹配（卷目录下运行）
suppressMessages({library(parallel); library(car); library(Matching)}); RNGkind("L'Ecuyer-CMRG"); set.seed(13)
source("../common/code/prep_nhefs.R"); d <- nhefs.nmv
x <- model.matrix(~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2), d)[, -1]
est <- function(j) { z <- d$qsmk[j]; y <- d$wt82_71[j]; X <- x[j, ]; e <- glm(z ~ X, family = binomial)$fitted.values; m1 <- glm(y ~ X, weights = z)$fitted.values; m0 <- glm(y ~ X, weights = 1 - z)$fitted.values
  H <- list(tau = 0*e + 1, tauT = e, tauC = 1 - e, tauO = e*(1 - e)); w <- sapply(H, function(h) { a <- z*h/e; b <- (1 - z)*h/(1 - e); sum(a*y)/sum(a) - sum(b*y)/sum(b) }); r <- sapply(H, function(h) weighted.mean(m1 - m0, h)); n1 <- sum(z); o <- e/(1 - e)
  c(w = w, r = r, dr = mean(m1 - m0 + z*(y - m1)/e - (1 - z)*(y - m0)/(1 - e)), drT = mean(y[z == 1]) - sum(o*(1 - z)*(y - m0) + z*m0)/n1) }
e0 <- est(seq_len(nrow(d))); b <- do.call(rbind, mclapply(1:1000, function(i) est(sample(nrow(d), replace = TRUE)), mc.cores = 8)); print(round(rbind(est = e0, se = apply(b, 2, sd)), 2)); write.csv(data.frame(k = names(e0), e = e0, se = apply(b, 2, sd)), "code/data/C07_estimands.csv", row.names = FALSE)
e <- glm(d$qsmk ~ x, family = binomial)$fitted.values; H <- list(1 + 0*e, e, 1 - e, e*(1 - e)); pr <- sapply(H, function(h) sapply(d[, c("age", "smokeintensity", "smokeyrs", "sex", "wt71")], function(v) weighted.mean(v, h))); colnames(pr) <- c("全部", "戒烟", "未戒烟", "重叠"); print(round(pr, 2)); write.csv(data.frame(e = e, z = d$qsmk), "code/data/C07_ps.csv", row.names = FALSE)
## ---- 第 15 章 ----
data(lalonde, package = "Matching"); y <- lalonde$re78; z <- lalonde$treat; X <- as.matrix(lalonde[, c("age", "educ", "black", "hisp", "married", "nodegr", "re74", "re75")])
ols <- function(y, z, x) { xc <- scale(x); f <- list(lm(y ~ z), lm(y ~ z + x), lm(y ~ z * xc)); t(sapply(f, function(m) c(est = unname(coef(m)[2]), se = sqrt(hccm(m, type = "hc2")[2, 2])))) }
print(ols(y, z, X)); m1 <- Match(Y = y, Tr = z, X = X, BiasAdjust = TRUE); print(c(m1$est, m1$se))
nsw <- as.data.frame(causaldata::nsw_mixtape); cps <- as.data.frame(causaldata::cps_mixtape); dat <- rbind(nsw[nsw$treat == 1, ], cps); dat$u74 <- as.numeric(dat$re74 == 0); dat$u75 <- as.numeric(dat$re75 == 0); cat("观察性数据", nrow(dat), sum(dat$treat), "\n")
y <- dat$re78; z <- dat$treat; X <- as.matrix(dat[, c("age", "educ", "black", "hisp", "marr", "nodegree", "re74", "re75", "u74", "u75")])
O <- ols(y, z, X); print(O); m2 <- Match(Y = y, Tr = z, X = X, BiasAdjust = TRUE); print(c(m2$est, m2$se)); df <- y[m2$index.treated] - y[m2$index.control]; dx <- X[m2$index.treated, ] - X[m2$index.control, ]; print(round(summary(lm(df ~ 1))$coef[1, ], 2)); print(round(summary(lm(df ~ dx))$coef[1, ], 2))
smd <- function(i1, i0) (colMeans(X[i1, ]) - colMeans(X[i0, ]))/apply(X[z == 1, ], 2, sd); write.csv(data.frame(v = colnames(X), before = smd(which(z == 1), which(z == 0)), after = smd(m2$index.treated, m2$index.control)), "code/data/C07_love.csv", row.names = FALSE); print(round(cbind(smd(which(z == 1), which(z == 0)), smd(m2$index.treated, m2$index.control)), 2))
