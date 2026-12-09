# M04：复现 Luque-Fernandez 等（2018）教程的 Box 1–8；真值按协变量的 120 种组合精确计算
# 在卷目录下运行：Rscript code/M04_tutorial.R
gen <- function(n) {
  w1 <- rbinom(n, 1, 0.5); w2 <- rbinom(n, 1, 0.65)
  w3 <- round(runif(n, 0, 4)); w4 <- round(runif(n, 0, 5))
  A <- rbinom(n, 1, plogis(-5 + 0.05*w2 + 0.25*w3 + 0.6*w4 + 0.4*w2*w4))
  lp <- -1 - 0.1*w1 + 0.35*w2 + 0.25*w3 + 0.20*w4 + 0.15*w2*w4
  Y1 <- rbinom(n, 1, plogis(lp + 1)); Y0 <- rbinom(n, 1, plogis(lp))
  data.frame(w1, w2, w3, w4, A, Y = Y1*A + Y0*(1 - A), Y.1 = Y1, Y.0 = Y0)
}
# ---- 真值 ----
g <- expand.grid(w1 = 0:1, w2 = 0:1, w3 = 0:4, w4 = 0:5)
p <- 0.5 * ifelse(g$w2 == 1, .65, .35) * c(.125,.25,.25,.25,.125)[g$w3+1] * c(.1,.2,.2,.2,.2,.1)[g$w4+1]
e <- with(g, plogis(-5 + 0.05*w2 + 0.25*w3 + 0.6*w4 + 0.4*w2*w4))
lp <- with(g, -1 - 0.1*w1 + 0.35*w2 + 0.25*w3 + 0.20*w4 + 0.15*w2*w4)
EY1 <- sum(p*plogis(lp+1)); EY0 <- sum(p*plogis(lp)); mor <- function(a, b) a*(1-b)/((1-a)*b)
cat(sprintf("权重和 %.3f；真值 EY1=%.4f EY0=%.4f ATE=%.4f MOR=%.3f 条件OR=%.3f\n", sum(p), EY1, EY0, EY1-EY0, mor(EY1,EY0), exp(1)))
cat(sprintf("真实倾向评分：最小 %.4f 最大 %.4f 平均 %.4f；<0.01 的人占 %.3f\n", min(e), max(e), sum(p*e), sum(p[e<.01])))
# ---- Box 1–8 ----
set.seed(7722); d <- gen(10000); n <- nrow(d)
ci <- function(est, ic) sprintf("%.4f (%.4f, %.4f)", est, est-1.96*sd(ic)/sqrt(n), est+1.96*sd(ic)/sqrt(n))
dmor <- function(a, b, D1, D0) (1-b)/b/(1-a)^2*D1 - a/(1-a)/b^2*D0
m <- glm(Y ~ A + w1 + w2 + w3 + w4, binomial, d)
QA <- fitted(m); Q1 <- predict(m, transform(d, A=1), type="response"); Q0 <- predict(m, transform(d, A=0), type="response")
cat(sprintf("g 计算：ATE %.4f MOR %.3f\n", mean(Q1-Q0), mor(mean(Q1), mean(Q0))))
gW <- fitted(glm(A ~ w1 + w2 + w3 + w4, binomial, d)); cat("估计的倾向评分："); print(round(summary(gW), 4))
H1 <- d$A/gW; H0 <- (1-d$A)/(1-gW)
eps <- coef(glm(d$Y ~ -1 + H0 + H1 + offset(qlogis(QA)), family = binomial)); cat("epsilon:", signif(eps, 4), "\n")
Q0s <- plogis(qlogis(Q0) + eps[1]/(1-gW)); Q1s <- plogis(qlogis(Q1) + eps[2]/gW)
a <- mean(Q1s); b <- mean(Q0s)
D1 <- H1*(d$Y-Q1s) + Q1s - a; D0 <- H0*(d$Y-Q0s) + Q0s - b
cat("TMLE ATE", ci(a-b, D1-D0), " MOR", ci(mor(a,b), dmor(a,b,D1,D0)), " IC 均值", signif(mean(D1-D0),3), "\n")
cat("表 1 前 5 行\n"); print(round(cbind(Q1, Q0, gW, d1 = Q1s-Q0s)[1:5,], 4))
cat("naive OR", exp(coef(m)[2]), exp(confint.default(m)[2,]), "\n")
a <- mean(H1*(d$Y-Q1)+Q1); b <- mean(H0*(d$Y-Q0)+Q0); D1 <- H1*(d$Y-Q1)+Q1-a; D0 <- H0*(d$Y-Q0)+Q0-b
cat("AIPTW ATE", ci(a-b, D1-D0), " MOR", ci(mor(a,b), dmor(a,b,D1,D0)), "\n")
cat(sprintf("最大权重 %.0f；处理组中 gW<0.01 的人数 %d\n", max(H1), sum(d$A==1 & gW<.01)))
