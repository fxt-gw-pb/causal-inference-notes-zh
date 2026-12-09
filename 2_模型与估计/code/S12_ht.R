# 技术要点 12.1：Horvitz–Thompson 与 Hájek 估计量的比较
source("../common/code/prep_nhefs.R"); d <- nhefs.nmv
ps <- fitted(glm(qsmk ~ sex + race + age + I(age^2) + factor(education) + smokeintensity + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + factor(exercise) + factor(active) + wt71 + I(wt71^2), binomial, d))
A <- d$qsmk
ht <- function(Y) c(mean(A*Y/ps), mean((1-A)*Y/(1-ps)))
hj <- function(Y) c(sum(A*Y/ps)/sum(A/ps), sum((1-A)*Y/(1-ps))/sum((1-A)/(1-ps)))
cat("E[I(A=1)/f], E[I(A=0)/f]:", mean(A/ps), mean((1-A)/(1-ps)), "\n")
for (c0 in c(0, 100, 1000)) { Y <- d$wt82_71 + c0; cat("Y +", c0, " HT:", round(c(ht(Y), -diff(ht(Y))), 2), " Hajek:", round(c(hj(Y), -diff(hj(Y))), 2), "\n") }
