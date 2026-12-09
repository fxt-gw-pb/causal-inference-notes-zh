# M04：靶向更新示意图的数据。结局模型故意只含 A（漏掉全部混杂），倾向评分模型正确。在卷目录下运行
src <- readLines("code/M04_tutorial.R"); eval(parse(text = src[grep("^gen <-", src):(grep("^# ---- 真值", src) - 1)]))
set.seed(7722); d <- gen(10000); n <- nrow(d)
m <- glm(Y ~ A, binomial, d); QA <- fitted(m); q <- function(v) predict(m, data.frame(A = rep(v, n)), type = "response"); Q1 <- q(1); Q0 <- q(0)
g <- fitted(glm(A ~ w2*w4 + w3, binomial, d)); H1 <- d$A/g; H0 <- (1-d$A)/(1-g)
eps <- coef(glm(d$Y ~ -1 + H0 + H1 + offset(qlogis(QA)), family = binomial))
up <- function(e0, e1) c(mean(plogis(qlogis(Q1) + e1/g)), mean(plogis(qlogis(Q0) + e0/(1-g))))
s <- up(eps[1], eps[2]); cat("eps0, eps1:", signif(eps, 4), "\n初始 EY1, EY0, ATE:", round(c(mean(Q1), mean(Q0), mean(Q1-Q0)), 4), "\n更新后:", round(c(s, s[1]-s[2]), 4), "  真值 0.7866 0.5937 0.1929\n")
a1 <- mean(H1*(d$Y-Q1)+Q1); a0 <- mean(H0*(d$Y-Q0)+Q0); cat("AIPTW:", round(c(a1, a0, a1-a0), 4), "\n")
Q1s <- plogis(qlogis(Q1)+eps[2]/g); Q0s <- plogis(qlogis(Q0)+eps[1]/(1-g)); ic <- H1*(d$Y-Q1s)-H0*(d$Y-Q0s)+Q1s-Q0s
cat("TMLE ATE 的 SE", sd(ic)/sqrt(n), "\n")
t <- seq(0, 2, .02)                                             # 沿 (eps0, eps1) 方向走的比例：0 = 初始，1 = 估计值
r <- t(sapply(t, function(k) { u <- up(k*eps[1], k*eps[2]); q1 <- plogis(qlogis(Q1)+k*eps[2]/g); q0 <- plogis(qlogis(Q0)+k*eps[1]/(1-g))
  c(t = k, ate = u[1]-u[2], score = mean(H1*(d$Y-q1) - H0*(d$Y-q0)), ll = mean(dbinom(d$Y, 1, ifelse(d$A==1, q1, q0), log = TRUE))) }))
write.csv(r, "code/data/M04_target.csv", row.names = FALSE); print(round(r[c(1, 26, 51, 76, 101), ], 4))
