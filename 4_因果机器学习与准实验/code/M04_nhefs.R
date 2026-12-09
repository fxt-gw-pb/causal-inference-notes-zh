# M04：NHEFS 戒烟与体重变化的 TMLE：手写版（logistic 波动）与 tmle 包 + Super Learner。在卷目录下运行
suppressPackageStartupMessages({library(tmle); library(SuperLearner)}); source("../common/code/prep_nhefs.R")
z <- nhefs.nmv; Y <- z$wt82_71; A <- z$qsmk; n <- length(Y); cat("n =", n, "\n")
W <- with(z, data.frame(sex = as.numeric(as.character(sex)), race = as.numeric(as.character(race)), age, si = smokeintensity, sy = smokeyrs, wt = wt71,
     model.matrix(~ factor(education) + factor(exercise) + factor(active))[, -1]))
names(W) <- make.names(names(W)); W2 <- transform(W, age2 = age^2, si2 = si^2, sy2 = sy^2, wt2 = wt^2)
# ---- 手写 ----
a <- min(Y); b <- max(Y); Ys <- (Y - a)/(b - a)                       # 缩放到 [0, 1]
D <- data.frame(A, W2); m <- glm(Ys ~ . + A:si, quasibinomial, D)
p <- function(v) predict(m, transform(D, A = v), type = "response"); QA <- fitted(m); Q1 <- p(1); Q0 <- p(0)
g <- fitted(glm(A ~ ., binomial, W2)); H1 <- A/g; H0 <- (1 - A)/(1 - g)
eps <- coef(glm(Ys ~ -1 + H0 + H1 + offset(qlogis(QA)), family = quasibinomial))
Q1s <- plogis(qlogis(Q1) + eps[2]/g); Q0s <- plogis(qlogis(Q0) + eps[1]/(1 - g))
out <- function(lab, est, ic) { s <- sd(ic)/sqrt(n)*(b-a); e <- est*(b-a); cat(sprintf("%-28s %.2f (SE %.2f; %.2f, %.2f)\n", lab, e, s, e-1.96*s, e+1.96*s)); data.frame(lab, est=e, se=s) }
ic <- function(q1, q0) H1*(Ys-q1) - H0*(Ys-q0) + q1 - q0
cat("倾向评分范围", round(range(g), 3), " epsilon", signif(eps, 3), " g 公式", round(mean(Q1-Q0)*(b-a), 3), "\n")
R <- rbind(out("AIPW，参数模型", mean(ic(Q1, Q0)), ic(Q1, Q0)), out("TMLE，参数模型", mean(Q1s - Q0s), ic(Q1s, Q0s)))
cat("EIC 均值（更新前、后）", signif(mean(ic(Q1,Q0) - mean(Q1-Q0))*(b-a), 3), signif(mean(ic(Q1s,Q0s) - mean(Q1s-Q0s))*(b-a), 3), "\n")
# ---- tmle 包 ----
lib <- c("SL.mean", "SL.glm", "SL.glmnet", "SL.gam", "SL.ranger"); set.seed(27); t0 <- Sys.time()
f <- suppressWarnings(tmle(Y, A, W, family = "gaussian", Q.SL.library = lib, g.SL.library = lib)); print(Sys.time() - t0)
e <- f$estimates$ATE; cat(sprintf("TMLE + SL %.2f (%.2f, %.2f)\n", e$psi, e$CI[1], e$CI[2])); R <- rbind(R, data.frame(lab = "TMLE，Super Learner", est = e$psi, se = sqrt(e$var.psi)))
cat("结局模型的权重\n"); print(round(f$Qinit$coef, 3)); cat("倾向评分的权重\n"); print(round(f$g$coef, 3)); cat("类型", f$Qinit$type, "| g 界", f$gbound, "| g 范围", round(range(f$g$g1W), 3), "\n")
write.csv(R, "code/data/M04_nhefs.csv", row.names = FALSE)
