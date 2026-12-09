# C11 复现：Ding 26.5.2 节主层评分加权（在卷目录下运行：Rscript code/C11_psw_jobs.R）
# 原书读入 jobsdata.csv；这里用 R 包 mediation 自带的同一份 jobs 数据（899 人），函数照原书
data(jobs, package = "mediation"); jobsdata = jobs
psw = function(Z, M, Y, X) {
  pi.10 = mean(M[Z==1]); pi.00 = 1 - pi.10
  ps.10 = glm(M ~ X, family = binomial, weights = Z)$fitted.values
  ps.00 = 1 - ps.10
  tau.10 = mean(Y[Z==1&M==1]) - mean(Y[Z==0]*ps.10[Z==0])/pi.10
  tau.00 = mean(Y[Z==1&M==0]) - mean(Y[Z==0]*ps.00[Z==0])/pi.00
  c(tau.10, tau.00)
}
psw.boot = function(Z, M, Y, X, n.boot = 500){
  point.est = psw(Z, M, Y, X); n = length(Z)
  boot.est = replicate(n.boot, { id.boot = sample(1:n, n, replace = TRUE)
    psw(Z[id.boot], M[id.boot], Y[id.boot], X[id.boot, ]) })
  boot.se = apply(boot.est, 1, sd)
  res = rbind(point.est, boot.se); rownames(res) = c("est", "se"); colnames(res) = c("tau10", "tau00"); res
}
getX = lm(treat ~ sex + age + marital + nonwhite + educ + income, data = jobsdata)
X = model.matrix(getX)[, -1]; Z = jobsdata$treat; M = jobsdata$comply; Y = jobsdata$job_seek
print(table(Z, M)); set.seed(26); print(suppressWarnings(psw.boot(Z, M, Y, X)))
