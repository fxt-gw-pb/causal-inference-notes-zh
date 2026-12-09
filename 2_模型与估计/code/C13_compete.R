# C13：Young 等（2020）的前列腺癌试验（公开数据，Hmisc/hbiostat 的 prostate）。在卷目录下运行：Rscript code/C13_compete.R
suppressMessages({library(survival); library(cmprsk)})
f <- "code/data/C13_prostate.csv"
if (!file.exists(f)) {
  load("../src/ext/C13/data/prostate.rda"); p <- as.data.frame(prostate)
  p <- p[p$rx %in% c("placebo", "5.0 mg estrogen"), ]
  o <- data.frame(rx = as.integer(p$rx == "5.0 mg estrogen"), dtime = as.numeric(p$dtime),
    cause = ifelse(p$status == "alive", 0, ifelse(p$status == "dead - prostatic ca", 1, 2)),
    act = as.integer(p$pf == "normal activity"), age = cut(as.numeric(p$age), c(0, 59.9, 75.9, 100), labels = c("<60","60-75",">75")),
    hgb = as.integer(as.numeric(p$hg) < 12), hx = as.integer(p$hx))
  write.csv(o, f, row.names = FALSE)
}
d <- read.csv(f); d$age[is.na(d$age)] <- "60-75"; d$id <- seq_len(nrow(d)); K <- 60
cat("人数", table(d$rx), "\n"); print(with(d[d$dtime < K, ], table(rx, cause)))
## 人-月数据：Y 前列腺癌死亡，D 其他死亡，C 失访
long <- function(d) {
  n <- pmin(d$dtime + 1, K); x <- d[rep(seq_len(nrow(d)), n), ]; x$k <- sequence(n) - 1
  last <- x$k == x$dtime
  x$Y <- as.integer(last & x$cause == 1); x$D <- as.integer(last & x$cause == 2); x$C <- as.integer(last & x$cause == 0); x }
## 模型形式按原文附录 A.2.2：D 用二次项且不含交互，失访模型不含血红蛋白
fit <- function(d) {
  x <- long(d); v <- " + act + age + hgb + hx"
  fD <- glm(as.formula(paste("D ~ rx + k + I(k^2)", v)), binomial, x, subset = C == 0)
  fY <- glm(as.formula(paste("Y ~ rx*(k + I(k^2) + I(k^3))", v)), binomial, x, subset = C == 0 & D == 0)
  b <- d[rep(seq_len(nrow(d)), each = K), ]; b$k <- rep(0:(K-1), nrow(d)); N <- nrow(d)
  out <- sapply(0:1, function(a) { b$rx <- a
    p <- matrix(predict(fY, b, type = "response"), K); q <- matrix(predict(fD, b, type = "response"), K)
    S1 <- apply(1 - p, 2, cumprod); S1 <- rbind(1, S1[-K, , drop = FALSE]); S2 <- apply((1-p)*(1-q), 2, cumprod); S2 <- rbind(1, S2[-K, , drop = FALSE])
    list(direct = cumsum(rowMeans(p*S1)), total = cumsum(rowMeans(p*(1-q)*S2)), other = cumsum(rowMeans(q*S2))) }, simplify = FALSE)
  ## IPW（Aalen–Johansen 式，删失权重；直接效应再乘竞争事件权重）
  cen <- x$k >= 50; fC <- suppressWarnings(glm(C ~ rx + act + age + hx, binomial, x[cen, ]))
  pc <- rep(0, nrow(x)); pc[cen] <- predict(fC, x[cen, ], type = "response"); pd <- predict(fD, x, type = "response")
  x$wc <- ave(1 - pc, x$id, FUN = cumprod); x$wd <- ave(1 - pd, x$id, FUN = cumprod)
  ip <- lapply(0:1, function(a) { z <- x[x$rx == a & x$C == 0, ]; w <- 1/z$wc; w2 <- 1/(z$wc*z$wd); kk <- factor(z$k, 0:(K-1))
    s <- function(v) { r <- tapply(v, kk, sum); r[is.na(r)] <- 0; r }
    h2 <- s(z$D*w)/s(w); h1 <- s(z$Y*(1-z$D)*w)/s((1-z$D)*w); hd <- s(z$Y*(1-z$D)*w2)/s((1-z$D)*w2); h1[is.na(h1)] <- 0; h2[is.na(h2)] <- 0; hd[is.na(hd)] <- 0
    S <- c(1, cumprod((1-h1)*(1-h2))[-K]); Sd <- c(1, cumprod(1-hd)[-K]); list(total = cumsum(h1*(1-h2)*S), other = cumsum(h2*S), direct = cumsum(hd*Sd)) })
  list(g = out, ip = ip) }
r <- fit(d)
con <- function(r) unlist(lapply(c("total","other","direct"), function(m) unlist(lapply(c("g","ip"), function(t) { y <- sapply(1:2, function(a) r[[t]][[a]][[m]][K]); setNames(c(y, y[2]/y[1], y[2]-y[1]), paste(m, t, c("p0","p1","RR","RD"), sep = ".")) }))))
e <- con(r); set.seed(2020)
bt <- replicate(500, { i <- sample(nrow(d), replace = TRUE); z <- d[i, ]; z$id <- seq_along(i); tryCatch(con(suppressWarnings(fit(z))), error = function(e) rep(NA, length(e))) })
ci <- apply(bt, 1, quantile, c(.025, .975), na.rm = TRUE)
tab <- data.frame(name = names(e), est = e, lo = ci[1, ], hi = ci[2, ]); print(cbind(tab[1], round(tab[-1], 3)), row.names = FALSE)
write.csv(tab, "code/data/C13_est.csv", row.names = FALSE)
cv <- do.call(rbind, lapply(c("total","other","direct"), function(m) do.call(rbind, lapply(1:2, function(a) data.frame(m = m, rx = a-1, k = 1:K, g = as.numeric(r$g[[a]][[m]]), ip = as.numeric(r$ip[[a]][[m]]))))))
write.csv(cv, "code/data/C13_curves.csv", row.names = FALSE)
## 经典分析：特定原因 HR、部分分布 HR、1-KM 与累积发生率
d$t <- pmin(d$dtime + .5, K); d$c <- ifelse(d$dtime >= K, 0, d$cause)
cl <- rbind(cs = summary(coxph(Surv(t, c == 1) ~ rx, d))$conf.int[c(1, 3, 4)], other = summary(coxph(Surv(t, c == 2) ~ rx, d))$conf.int[c(1, 3, 4)],
  all = summary(coxph(Surv(t, c > 0) ~ rx, d))$conf.int[c(1, 3, 4)], sub = summary(crr(d$t, d$c, cov1 = cbind(rx = d$rx)))$conf.int[c(1, 3, 4)])
cr <- function(d) { z <- timepoints(cuminc(d$t, d$c, d$rx), K)$est; z["1 1", 1]/z["0 1", 1] }; set.seed(1)
cl <- rbind(cl, cifratio = c(cr(d), quantile(replicate(1000, cr(d[sample(nrow(d), replace = TRUE), ])), c(.025, .975))))
print(round(cl, 3)); write.csv(cl, "code/data/C13_classic.csv"); print(timepoints(cuminc(d$t, d$c, d$rx), K)$est)
## 模拟：治疗对目标事件没有作用，只使竞争事件的危险率变为 2.5 倍
set.seed(9); n <- 4e5; A <- rbinom(n, 1, .5)
run <- function(th) { U <- if (th > 0) rgamma(n, 1/th, 1/th) else rep(1, n)
  TY <- rexp(n, .10*U); TD <- rexp(n, .08*ifelse(A == 1, 2.5, 1)*U); t <- pmin(TY, TD, 5); c <- ifelse(t == 5, 0, ifelse(TY < TD, 1, 2))
  tot <- tapply(c == 1, A, mean); tru <- tapply(TY <= 5, A, mean); km <- 1 - summary(survfit(Surv(t, c == 1) ~ A), times = 5)$surv
  cs <- exp(coef(coxph(Surv(t, c == 1) ~ A))); sub <- { tt <- ifelse(c == 2, 5, t); exp(coef(coxph(Surv(tt, c == 1) ~ A))) }
  oth <- tapply(c == 2, A, mean)
  c(tot0 = tot[[1]], tot1 = tot[[2]], oth0 = oth[[1]], oth1 = oth[[2]], tru0 = tru[[1]], tru1 = tru[[2]], km0 = km[1], km1 = km[2], csHR = cs[[1]], subHR = sub[[1]]) }
s <- rbind(独立 = run(0), 共同原因 = run(1)); print(round(s, 3)); write.csv(s, "code/data/C13_sim.csv")
