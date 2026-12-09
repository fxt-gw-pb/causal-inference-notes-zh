# Q03：复现 Lopez Bernal 等 2017 的西西里禁烟分析（数据：作者公开的 sicily.csv），并作敏感性分析
options(width = 130); d <- read.csv("../src/ext/Q03/gh/sicily.csv"); d$rate <- d$aces / d$stdpop * 1e5; n <- nrow(d)
for (k in 1:2) { d[[paste0("s", k)]] <- sin(2 * pi * k * d$month / 12); d[[paste0("c", k)]] <- cos(2 * pi * k * d$month / 12) }
cat("月数", n, " 禁烟前后", table(d$smokban), " 病例范围", range(d$aces), "\n"); print(tapply(d$rate, d$smokban, mean))
rr <- function(f, v = "smokban") { s <- summary(f)$coef[v, ]; round(c(RR = exp(s[[1]]), lo = exp(s[[1]] - 1.96 * s[[2]]), hi = exp(s[[1]] + 1.96 * s[[2]]), P = s[[4]], disp = summary(f)$dispersion), 4) }
fit <- function(rhs, fam = quasipoisson, data = d) glm(as.formula(paste("aces ~ offset(log(stdpop)) +", rhs)), family = fam, data = data); S <- "+ s1 + c1 + s2 + c2"
m1 <- fit("smokban + time", poisson); m2 <- fit("smokban + time"); m3p <- fit(paste("smokban + time", S), poisson); m3 <- fit(paste("smokban + time", S)); m4 <- fit(paste("smokban + time + I((time - 36) * smokban)", S)); m4w <- fit(paste("smokban + time + I(time * smokban)", S))
cat("\n模型 1 Poisson          "); print(rr(m1)); cat("模型 2 拟 Poisson       "); print(rr(m2)); cat("模型 3 Poisson + 季节   "); print(rr(m3p)); cat("模型 3 拟 Poisson + 季节"); print(rr(m3))
cat("每年趋势 RR（模型 3）", round(exp(12 * coef(m3)["time"]), 4), "\n模型 4 水平改变（T - 36）"); print(rr(m4)); cat("模型 4 斜率改变（每月）  "); print(rr(m4, "I((time - 36) * smokban)")); cat("未中心化时的 beta2       "); print(rr(m4w)); cat("未中心化时的斜率改变     "); print(rr(m4w, "I(time * smokban)")); print(anova(m3, m4, test = "F"))
cat("\n自相关（偏差残差）lag 1-12\n"); for (m in list(m2, m3)) { r <- residuals(m, "deviance"); print(round(acf(r, 12, plot = FALSE)$acf[-1], 2)); print(round(pacf(r, 12, plot = FALSE)$acf[, 1, 1], 2)); cat("Ljung-Box lag 12 P =", round(Box.test(r, 12, "Ljung-Box")$p.value, 4), "\n") }
# Newey-West（HAC）标准误，滞后 3；乘 n/(n-p)，用 t 分位数
nw <- function(f, L, v = "smokban") { X <- model.matrix(f); u <- X * (f$y - fitted(f)); M <- crossprod(u); for (l in seq_len(L)) { G <- crossprod(u[-(1:l), , drop = FALSE], u[1:(nrow(u) - l), , drop = FALSE]); M <- M + (1 - l / (L + 1)) * (G + t(G)) }; B <- solve(crossprod(X * sqrt(fitted(f)))); s <- sqrt((B %*% M %*% B)[v, v] * nrow(X) / df.residual(f)); q <- qt(.975, df.residual(f)); b <- coef(f)[[v]]; round(c(RR = exp(b), lo = exp(b - q * s), hi = exp(b + q * s)), 3) }
cat("模型 3，Newey-West 滞后 3、6："); print(nw(m3, 3)); print(nw(m3, 6))
# 各月天数不同，而作者的月人年没有按天数折算（2 月与 1 月几乎相同）
d$days <- as.integer(as.Date(sprintf("%d-%02d-01", d$year + (d$month == 12), d$month %% 12 + 1)) - as.Date(sprintf("%d-%02d-01", d$year, d$month)))
m5 <- fit(paste("offset(log(days)) + smokban + time", S)); m5c <- fit(paste("log(days) + smokban + time", S)); r <- residuals(m5, "deviance"); cat("\n按当月天数折算            "); print(rr(m5)); print(round(acf(r, 12, plot = FALSE)$acf[-1], 2)); print(round(pacf(r, 12, plot = FALSE)$acf[, 1, 1], 2)); cat("Ljung-Box lag 12 P =", round(Box.test(r, 12, "Ljung-Box")$p.value, 4), "\n"); print(nw(m5, 3)); cat("log(天数) 作协变量时的系数", round(summary(m5c)$coef["log(days)", 1:2], 2), "\n")
# 敏感性分析
out <- list(); add <- function(g, l, f, v = "smokban") { r <- rr(f, v); out[[length(out) + 1]] <<- data.frame(g = g, l = l, RR = r[[1]], lo = r[[2]], hi = r[[3]]) }
add("模型", "Poisson，不调整季节", m1); add("模型", "拟 Poisson，不调整季节", m2); add("模型", "拟 Poisson，两对 Fourier 项", m3); add("模型", "加入斜率改变", m4)
add("季节", "一对 Fourier 项", fit("smokban + time + s1 + c1")); add("季节", "月份指示变量", fit("smokban + time + factor(month)")); add("季节", "按当月天数折算", m5)
for (L in 1:3) { d$z <- as.integer(d$time > 36 + L); add("滞后", paste("滞后", L, "个月"), fit(paste("z + time", S)), "z") }
add("趋势", "不含趋势，只调整季节", fit(paste("smokban", S))); add("趋势", "二次趋势", fit(paste("smokban + time + I(time^2)", S))); add("数据", "只用禁烟前后各 23 个月", fit(paste("smokban + time", S), data = d[d$time > 13, ]))
o <- do.call(rbind, out); print(o, digits = 3); write.csv(o, "code/data/Q03_sens.csv", row.names = FALSE)
# 假想的实施时间：只用禁烟前的 36 个月
p <- do.call(rbind, lapply(12:24, function(t0) { e <- d[d$time <= 36, ]; e$z <- as.integer(e$time > t0); r <- rr(fit(paste("z + time", S), data = e), "z"); data.frame(t0 = t0, RR = r[[1]], lo = r[[2]], hi = r[[3]]) })); print(p, digits = 3); write.csv(p, "code/data/Q03_plac.csv", row.names = FALSE)
N <- data.frame(time = 1:590 / 10, stdpop = 1e5); N$month <- (N$time - 1) %% 12 + 1; for (k in 1:2) { N[[paste0("s", k)]] <- sin(2 * pi * k * N$month / 12); N[[paste0("c", k)]] <- cos(2 * pi * k * N$month / 12) }
F0 <- transform(N, s1 = 0, c1 = 0, s2 = 0, c2 = 0); pr <- function(f, D, z) predict(f, transform(D, smokban = z), type = "response"); b <- as.integer(N$time >= 36.5)
write.csv(data.frame(time = N$time, ban = b, m1 = pr(m1, N, b), m1cf = pr(m1, N, 0), m3 = pr(m3, N, b), m3cf = pr(m3, N, 0), m3d = pr(m3, F0, b), m3dcf = pr(m3, F0, 0), m4d = pr(m4, F0, b)), "code/data/Q03_pred.csv", row.names = FALSE); write.csv(cbind(d[, 1:8], r2 = residuals(m2, "deviance"), r3 = residuals(m3, "deviance"), r5 = residuals(m5, "deviance")), "code/data/Q03_data.csv", row.names = FALSE)
pre <- fit("time", poisson, d[d$smokban == 0, ]); cat("只用禁烟前数据的趋势，每月 RR", round(exp(coef(pre)["time"]), 4), "\n")
cf <- sum(predict(m3, transform(d, smokban = 0), type = "response")[d$smokban == 1]); cat("禁烟后观察病例", sum(d$aces[d$smokban == 1]), " 模型 3 反事实预期", round(cf), "\n")
