# M03：AIPW 误差的三项分解（Wager 定理 3.2 的证明）与已知倾向评分时的方差（推论 3.3）。模拟数据。
# 在卷目录运行：JOBS=8 Rscript code/M03_sim.R
suppressMessages({library(parallel); library(ranger)})
J <- as.integer(Sys.getenv("JOBS", "4")); B1 <- as.integer(Sys.getenv("B1", "300")); B2 <- as.integer(Sys.getenv("B2", "2000"))
RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
e0  <- function(x) plogis(1.5 * (x[, 1] - .5) + 1.5 * (x[, 2] - .5))
m0  <- function(x) 1 + 2 * sin(pi * x[, 1]) + x[, 3]
tau <- function(x) 1 + x[, 2]
gen <- function(n) { x <- matrix(runif(4 * n), n, dimnames = list(NULL, paste0("x", 1:4))); w <- rbinom(n, 1, e0(x))
  list(x = x, w = w, y = m0(x) + w * tau(x) + rnorm(n)) }
rf <- function(x, y, new) predict(ranger(x = as.data.frame(x), y = y, num.trees = 300, min.node.size = 10, num.threads = 1), as.data.frame(new), num.threads = 1)$predictions
knn <- function(x, new, y, k = 15) { D <- outer(rowSums(new^2), rowSums(x^2), `+`) - 2 * new %*% t(x); apply(D, 1, function(v) mean(y[order(v)[1:k]])) }
clip <- function(p) pmin(pmax(p, .05), .95)
tau0 <- 1.5
# V*：用大样本数值积分
z <- gen(1e6)$x; Vs <- var(tau(z)) + mean(1 / (1 - e0(z))) + mean(1 / e0(z))
# 理论上已知权重的 IPW 多出的方差：E[e(1-e){mu1/e + mu0/(1-e)}^2]
ex <- mean(e0(z) * (1 - e0(z)) * ((m0(z) + tau(z)) / e0(z) + m0(z) / (1 - e0(z)))^2)
cat(sprintf("V* = %.3f；已知权重的 IPW 方差 = %.3f\n", Vs, Vs + ex))

# A 三项分解，只看 m(1) 在一半样本上的误差
one <- function(n, cf) { d <- gen(n); a <- seq_len(n / 2); b <- if (cf) setdiff(seq_len(n), a) else a
  tr <- b[d$w[b] == 1]; xa <- d$x[a, ]; w <- d$w[a]; y <- d$y[a]; mu <- m0(xa) + tau(xa); e <- e0(xa)
  dm <- rf(d$x[tr, ], d$y[tr], xa) - mu; di <- 1 / clip(rf(d$x[b, ], d$w[b], xa)) - 1 / e
  sqrt(n) * c(t1 = mean(dm * (1 - w / e)), t2 = mean(w * (y - mu) * di), t3 = -mean(w * dm * di)) }
A <- do.call(rbind, lapply(c(500, 1000, 2000, 4000, 8000), function(n) do.call(rbind, lapply(c(TRUE, FALSE), function(cf) {
  r <- do.call(rbind, mclapply(1:B1, function(i) one(n, cf), mc.cores = J)); tot <- rowSums(r)
  data.frame(n, cf, t(sqrt(colMeans(r^2))), total = sqrt(mean(tot^2)), mean_total = mean(tot)) }))))
print(round(A, 3), row.names = FALSE); write.csv(A, "code/data/M03_terms.csv", row.names = FALSE)

# B 已知与估计的倾向评分，n = 1000，5 折交叉拟合
est <- function(n = 1000, K = 5) { d <- gen(n); x <- d$x; w <- d$w; y <- d$y; e <- e0(x); f <- sample(rep(1:K, length.out = n))
  el <- fitted(glm(w ~ x[, 1] + x[, 2], family = binomial)); g <- array(0, c(n, 2, 2)); h <- numeric(n)
  for (k in 1:K) { te <- f == k; h[te] <- clip(rf(x[!te, ], w[!te], x[te, ]))
    for (a in 0:1) { tr <- !te & w == a; g[te, a + 1, 1] <- rf(x[tr, ], y[tr], x[te, ]); g[te, a + 1, 2] <- knn(x[tr, ], x[te, ], y[tr]) } }
  ai <- function(g, e) { s <- g[, 2] - g[, 1] + w * (y - g[, 2]) / e - (1 - w) * (y - g[, 1]) / (1 - e); c(mean(s), sd(s) / sqrt(n)) }
  ip <- function(e) { s <- w * y / e - (1 - w) * y / (1 - e); c(mean(s), NA) }
  c(ipw_true = ip(e), ipw_logit = ip(el), aipw_true_rf = ai(g[, , 1], e), aipw_true_knn = ai(g[, , 2], e), aipw_rf_rf = ai(g[, , 1], h), reg_rf = c(mean(g[, 2, 1] - g[, 1, 1]), NA)) }
R <- do.call(rbind, mclapply(1:B2, function(i) est(), mc.cores = J)); P <- R[, seq(1, ncol(R), 2)]; S <- R[, seq(2, ncol(R), 2)]
colnames(P) <- sub("1$", "", colnames(P))
out <- data.frame(est = colnames(P), bias = colMeans(P) - tau0, rootn_sd = sqrt(1000) * apply(P, 2, sd), cover = colMeans(abs(P - tau0) < 1.96 * S), eff = sqrt(Vs), ipw_theory = sqrt(Vs + ex))
print(out, digits = 3, row.names = FALSE); write.csv(out, "code/data/M03_known.csv", row.names = FALSE); write.csv(P, "code/data/M03_known_draws.csv", row.names = FALSE)
