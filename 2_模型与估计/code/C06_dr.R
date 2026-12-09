# 配套 C06（Ding 第 12 章）：书中模拟与 NHEFS 应用（卷目录下运行，8 个进程，约 1 分钟）
library(parallel)
OS_est = function(z, y, x, out.family = gaussian, truncps = c(0, 1))
{
  pscore   = glm(z ~ x, family = binomial)$fitted.values
  pscore   = pmax(truncps[1], pmin(truncps[2], pscore))
  outcome1 = glm(y ~ x, weights = z, family = out.family)$fitted.values
  outcome0 = glm(y ~ x, weights = (1 - z), family = out.family)$fitted.values
  ace.reg = mean(outcome1 - outcome0)
  y.treat = mean(z*y/pscore); y.control = mean((1 - z)*y/(1 - pscore))
  one.treat = mean(z/pscore); one.control = mean((1 - z)/(1 - pscore))
  ace.ipw0 = y.treat - y.control; ace.ipw = y.treat/one.treat - y.control/one.control
  r.treat = mean(z*(y - outcome1)/pscore); r.control = mean((1 - z)*(y - outcome0)/(1 - pscore))
  c(reg = ace.reg, HT = ace.ipw0, Hajek = ace.ipw, DR = ace.reg + r.treat - r.control)
}
gen = function(case, n = 500) { x = matrix(rnorm(n*2), n, 2); x1 = cbind(1, x, exp(x)); ez = if (case %in% c(1, 3)) c(0, 1, 1, 0, 0) else c(-1, 0, 0, 1, -1)
  pscore = plogis(as.vector(x1 %*% ez)); z = rbinom(n, 1, pscore); b1 = b0 = c(1, 2, 1, 0, 0); if (case > 2) { b1 = c(1, 0, 0, .2, -.1); b0 = c(1, 0, 0, -.2, .1) }
  y1 = rnorm(n, x1 %*% b1); y0 = rnorm(n, x1 %*% b0); list(x = x, z = z, y = z*y1 + (1 - z)*y0, tau = as.vector(x1 %*% (b1 - b0))) }
tau = c(0, 0, 0.2*exp(.5), 0.2*exp(.5)); RNGkind("L'Ecuyer-CMRG"); set.seed(12)
for (k in 1:4) { R = do.call(rbind, mclapply(1:2000, function(i) suppressWarnings(with(gen(k), OS_est(z, y, x))), mc.cores = 8)); B = do.call(rbind, mclapply(1:100, function(i) { d = gen(k); apply(replicate(100, { j = sample(500, replace = TRUE); suppressWarnings(OS_est(d$z[j], d$y[j], d$x[j, ])) }), 1, sd) }, mc.cores = 8))
  cat("情形", k, "\n"); print(round(rbind(bias = colMeans(R) - tau[k], true.se = apply(R, 2, sd), est.se = colMeans(B)), 2)); write.csv(round(R - tau[k], 4), sprintf("code/data/C06_case%d.csv", k), row.names = FALSE) }
source("../common/code/prep_nhefs.R"); d = nhefs.nmv
x = model.matrix(~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2), d)[, -1]
e = OS_est(d$qsmk, d$wt82_71, x); b = do.call(rbind, mclapply(1:1000, function(i) { j = sample(nrow(d), replace = TRUE); OS_est(d$qsmk[j], d$wt82_71[j], x[j, ]) }, mc.cores = 8)); print(round(rbind(est = e, se = apply(b, 2, sd)), 2))
## 故意写错一个模型：只用性别
xs = x[, 1, drop = FALSE]; ps = function(X) glm(d$qsmk ~ X, family = binomial)$fitted.values; mu = function(X, w) glm(d$wt82_71 ~ X, weights = w)$fitted.values
dr = function(xp, xo) { p = ps(xp); m1 = mu(xo, d$qsmk); m0 = mu(xo, 1 - d$qsmk); mean(m1 - m0 + d$qsmk*(d$wt82_71 - m1)/p - (1 - d$qsmk)*(d$wt82_71 - m0)/(1 - p)) }
print(round(c(both = dr(x, x), ps.wrong = dr(xs, x), out.wrong = dr(x, xs), both.wrong = dr(xs, xs)), 2))
