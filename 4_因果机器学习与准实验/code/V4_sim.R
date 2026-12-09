# 卷四收尾的模拟：协变量取自 NHEFS，处理和结局按已知的模型生成，真值已知（卷目录下运行；B=1000 JOBS=24 约 15 分钟）
# 加大样本量：N=6264 SC=2 B=200 Rscript code/V4_sim.R，结果写入 V4_sim_n6264.csv
# 情形 1：两个模型都是“主效应 + 平方项”，参数模型设定正确；情形 2：处理和结局都另含体重与吸烟量的交错项 s(X)，参数模型误设
suppressMessages({library(grf); library(parallel)}); source("../common/code/prep_nhefs.R"); RNGkind("L'Ecuyer-CMRG"); set.seed(4)
z <- nhefs.nmv; n0 <- nrow(z); n <- as.integer(Sys.getenv("N", n0)); SC <- as.integer(strsplit(Sys.getenv("SC", "1 2"), " ")[[1]]); B <- as.integer(Sys.getenv("B", "500")); J <- as.integer(Sys.getenv("JOBS", "8"))
L <- ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2)
v <- c("sex", "race", "age", "education", "smokeintensity", "smokeyrs", "exercise", "active", "wt71")
ga <- glm(update(L, qsmk ~ .), binomial, z); gy <- lm(update(L, wt82_71 ~ qsmk + qsmk:smokeintensity + .), z); sg <- summary(gy)$sigma
z$lp <- predict(ga); z$m0 <- predict(gy, transform(z, qsmk = 0)); z$tau <- predict(gy, transform(z, qsmk = 1)) - z$m0
z$s <- ifelse((z$wt71 > median(z$wt71)) == (z$smokeintensity >= 20), 1, -1); cat("s(X) 的均值", round(mean(z$s), 3), " 真实 ATE", round(mean(z$tau), 3), "\n")
truth <- mean(z$tau)                       # 总体取 1566 人的经验分布，每次有放回抽 n 人（默认 1566）
cf5 <- function(X, y, sub, fold) { p <- numeric(length(y)); for (k in 1:5) { i <- fold != k & sub; p[fold == k] <- predict(regression_forest(X[i, ], y[i], num.trees = 500, num.threads = 1), X[fold == k, ])$predictions }; p }
one <- function(b, sc) {
  x <- z[sample(n0, n, replace = TRUE), ]; h <- if (sc == 2) x$s else 0
  e <- plogis(x$lp + 0.8*h); A <- rbinom(n, 1, e); Y <- x$m0 + x$tau*A + 3*h + rnorm(n, 0, sg); x$qsmk <- A; x$wt82_71 <- Y; X <- as.matrix(x[v]); all <- rep(TRUE, n)
  ps <- fitted(glm(update(L, qsmk ~ .), binomial, x)); mo <- lm(update(L, wt82_71 ~ qsmk + qsmk:smokeintensity + .), x)
  m1 <- predict(mo, transform(x, qsmk = 1)); m0 <- predict(mo, transform(x, qsmk = 0))
  au <- function(m1, m0, g) { u <- m1 - m0 + A*(Y - m1)/g - (1 - A)*(Y - m0)/(1 - g); c(mean(u), sd(u)/sqrt(n)) }
  fold <- sample(rep(1:5, length.out = n)); g <- pmin(pmax(cf5(X, A, all, fold), .01), .99); f1 <- cf5(X, Y, A == 1, fold); f0 <- cf5(X, Y, A == 0, fold)
  # TMLE：同一组交叉拟合的预测值，结局缩放到 [0, 1] 后作 logistic 波动
  a <- min(Y); r <- max(Y) - a; S <- function(u) qlogis(pmin(pmax((u - a)/r, .001), .999)); H1 <- A/g; H0 <- (1 - A)/(1 - g)
  ep <- coef(suppressWarnings(glm((Y - a)/r ~ -1 + H1 + H0 + offset(ifelse(A == 1, S(f1), S(f0))), family = quasibinomial))); t1 <- a + r*plogis(S(f1) + ep[1]/g); t0 <- a + r*plogis(S(f0) + ep[2]/(1 - g))
  cf <- average_treatment_effect(causal_forest(X, Y, A, num.trees = 1000, num.threads = 1))
  E <- rbind(crude = c(mean(Y[A == 1]) - mean(Y[A == 0]), NA), gform = c(mean(m1 - m0), NA), ipw = c(weighted.mean(Y[A == 1], 1/ps[A == 1]) - weighted.mean(Y[A == 0], 1/(1 - ps[A == 0])), NA),
             aipw = au(m1, m0, ps), plug = c(mean(f1 - f0), NA), dml = au(f1, f0, g), tmle = c(mean(t1 - t0), au(t1, t0, g)[2]), cf = unname(cf))
  data.frame(sc, b, k = rownames(E), est = E[, 1], se = E[, 2])
}
t0 <- Sys.time(); R <- do.call(rbind, lapply(SC, function(sc) do.call(rbind, mclapply(1:B, one, sc = sc, mc.cores = J)))); print(Sys.time() - t0)
S <- do.call(rbind, lapply(split(R, list(R$k, R$sc)), function(u) data.frame(sc = u$sc[1], k = u$k[1], B = nrow(u), bias = mean(u$est) - truth, sd = sd(u$est), rmse = sqrt(mean((u$est - truth)^2)), mcse = sd(u$est)/sqrt(nrow(u)),
  se = mean(u$se), cover = mean(abs(u$est - truth) < 1.96*u$se)))); rownames(S) <- NULL
print(cbind(S[1:3], round(S[-(1:3)], 3))); write.csv(S, if (n == n0) "code/data/V4_sim.csv" else sprintf("code/data/V4_sim_n%d.csv", n), row.names = FALSE)
