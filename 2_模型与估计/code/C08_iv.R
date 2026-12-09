# 配套 C08（Ding 第 21 章）：JOBS II 数据、FAR 置信集、几种处理不依从的分析（卷目录下运行）
suppressMessages({library(mediation); library(car)}); data(jobs); set.seed(21)
Z <- jobs$treat; D <- as.numeric(as.character(jobs$comply)); if (any(is.na(D))) D <- as.numeric(jobs$comply == "comply" | jobs$comply == 1); Y <- jobs$job_seek
X <- model.matrix(lm(treat ~ sex + age + marital + nonwhite + educ + income, jobs))[, -1]; print(table(Z, D)); cat("n", length(Z), "\n")
IV_Wald <- function(Z, D, Y) { a <- mean(D[Z==1]) - mean(D[Z==0]); b <- mean(Y[Z==1]) - mean(Y[Z==0]); c(a, b, b/a) }
IV_delta <- function(Z, D, Y) { e <- IV_Wald(Z, D, Y); A <- Y - D*e[3]; v <- var(A[Z==1])/sum(Z) + var(A[Z==0])/sum(1-Z); c(e[3], sqrt(v)/abs(e[1])) }
IV_Lin <- function(Z, D, Y, X) { X <- scale(X); a <- lm(D ~ Z*X)$coef[2]; b <- lm(Y ~ Z*X)$coef[2]; unname(b/a) }
n <- length(Z); b1 <- replicate(1000, { i <- sample(n, replace = TRUE); IV_Wald(Z[i], D[i], Y[i])[3] }); b2 <- replicate(1000, { i <- sample(n, replace = TRUE); IV_Lin(Z[i], D[i], Y[i], X[i, ]) })
e <- IV_delta(Z, D, Y); r <- rbind(delta = e, boot = c(e[1], sd(b1)), cov = c(IV_Lin(Z, D, Y, X), sd(b2))); print(round(cbind(r, r[, 1] - 1.96*r[, 2], r[, 1] + 1.96*r[, 2]), 3)); print(round(IV_Wald(Z, D, Y), 3))
far <- function(Z, D, Y, g) sapply(g, function(t) { A <- Y - t*D; 2*pnorm(-abs((mean(A[Z==1]) - mean(A[Z==0]))/sqrt(var(A[Z==1])/sum(Z) + var(A[Z==0])/sum(1-Z)))) }); g <- seq(-.4, .6, .001); cat("FAR:", range(g[far(Z, D, Y, g) >= .05]), "\n")
itt <- IV_Wald(Z, D, Y)[2]; s <- sqrt(var(Y[Z==1])/sum(Z) + var(Y[Z==0])/sum(1-Z)); cat("ITT", itt, itt - 1.96*s, itt + 1.96*s, " 符合方案", mean(Y[Z==1 & D==1]) - mean(Y[Z==0 & D==0]), " 按实际", mean(Y[D==1]) - mean(Y[D==0]), "\n")
## 模拟：依从与预后有关的随机试验
sim <- function(n = 1000) { U <- sample(c("a", "c", "n"), n, TRUE, c(.1, .6, .3)); Z <- rbinom(n, 1, .5); D <- ifelse(U == "a", 1, ifelse(U == "n", 0, Z)); base <- c(a = 50, c = 55, n = 45)[U]; Y <- base + 5*D + rnorm(n, 0, 10)
  c(ITT = mean(Y[Z==1]) - mean(Y[Z==0]), AT = mean(Y[D==1]) - mean(Y[D==0]), PP = mean(Y[Z==1 & D==1]) - mean(Y[Z==0 & D==0]), IV = IV_Wald(Z, D, Y)[3]) }
S <- t(replicate(4000, sim())); print(round(rbind(mean = colMeans(S), sd = apply(S, 2, sd)), 2)); write.csv(round(S, 4), "code/data/C08_sim.csv", row.names = FALSE)
## FAR 置信集的三种形状
shape <- function(p, sd) { set.seed(sd); n <- 200; Z <- rep(0:1, n/2); U <- sample(c("c", "n", "a"), n, TRUE, c(p, (1-p)/2, (1-p)/2)); D <- ifelse(U == "c", Z, as.numeric(U == "a")); Y <- 2*D + c(c = 0, n = -1, a = 1)[U] + rnorm(n); g <- seq(-10, 20, .02); data.frame(p = p, sd = sd, b = g, pv = far(Z, D, Y, g), tD = IV_Wald(Z, D, Y)[1]) }
pick <- function(p, want) for (s in 1:400) { x <- shape(p, s); k <- x$pv >= .05; ty <- if (all(k)) "全" else if (k[1] && k[length(k)]) "两段" else if (!k[1] && !k[length(k)]) "区间" else "其他"; if (ty == want) { cat(want, p, s, x$tD[1], range(x$b[k]), "\n"); if (want == "两段") print(range(x$b[!k])); return(cbind(x, type = want)) } }
F <- rbind(pick(.5, "区间"), pick(.1, "两段"), pick(.1, "全")); write.csv(F, "code/data/C08_far.csv", row.names = FALSE)
