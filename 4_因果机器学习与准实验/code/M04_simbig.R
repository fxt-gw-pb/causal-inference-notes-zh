# M04：只用 logistic 回归的估计量，重复 40000 次，核对表 27.2 中 AIPTW 与 TMLE-1 的偏倚。
#   Rscript M04_simbig.R <核数>
library(parallel); J <- as.integer(commandArgs(TRUE)[1]); n <- 1000; R <- 40000
one <- function(r, k) { set.seed(5e6 + r)
  w1 <- rbinom(n,1,.5); w2 <- rbinom(n,1,.65); w3 <- round(runif(n,0,4)); w4 <- round(runif(n,0,5))
  A <- rbinom(n,1,plogis(-5+k*w2+.25*w3+.6*w4+.4*w2*w4)); Y <- rbinom(n,1,plogis(-1+A-.1*w1+.35*w2+.25*w3+.2*w4+.15*w2*w4))
  X <- cbind(1,A,w1,w2,w3,w4); m <- glm.fit(X, Y, family=binomial()); b <- m$coefficients; l0 <- drop(X %*% b) - b[2]*A
  Q1 <- plogis(l0+b[2]); Q0 <- plogis(l0); g <- glm.fit(X[,-2], A, family=binomial())$fitted.values
  H1 <- A/g; H0 <- (1-A)/(1-g); H <- H1 - H0
  two <- suppressWarnings(glm.fit(cbind(H0,H1), Y, offset=l0+b[2]*A, family=binomial())$coefficients)
  uno <- suppressWarnings(glm.fit(cbind(H), Y, offset=l0+b[2]*A, family=binomial())$coefficients)
  c(gcomp=mean(Q1-Q0), aiptw=mean(H1*(Y-Q1)+Q1)-mean(H0*(Y-Q0)+Q0),
    tmle_two=mean(plogis(qlogis(Q1)+two[2]/g)-plogis(qlogis(Q0)+two[1]/(1-g))), tmle_one=mean(plogis(qlogis(Q1)+uno/g)-plogis(qlogis(Q0)-uno/(1-g))))
}
for (k in c(.05, .5)) { z <- simplify2array(mclapply(1:R, one, k = k, mc.cores = J)); cat("w2 的系数", k, " 真值 0.1929\n")
  print(round(rbind(均值 = rowMeans(z), MCSE = apply(z,1,sd)/sqrt(R), SD = apply(z,1,sd)), 4))
  b <- matrix(z["aiptw",], 1000); cat("AIPTW 每 1000 次的均值：范围", round(range(colMeans(b)), 4), "\n") }
