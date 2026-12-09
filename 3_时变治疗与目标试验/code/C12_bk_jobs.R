# C12 复现：Ding 例 27.3 的 Baron-Kenny 中介分析（在卷目录下运行：Rscript code/C12_bk_jobs.R）
# 原书读入 jobsdata.csv；这里用 R 包 mediation 自带的同一份 jobs 数据（899 人）
suppressMessages(library("car"))
data(jobs, package = "mediation")
jobsdata = jobs
BKmediation = function(Z, M, Y, X)
{
  mediator.reg   = lm(M ~ Z + X)
  mediator.Zcoef = mediator.reg$coef[2]
  mediator.Zse   = sqrt(hccm(mediator.reg)[2, 2])
  outcome.reg    = lm(Y ~ Z + M + X)
  outcome.Zcoef  = outcome.reg$coef[2]
  outcome.Zse    = sqrt(hccm(outcome.reg)[2, 2])
  outcome.Mcoef  = outcome.reg$coef[3]
  outcome.Mse    = sqrt(hccm(outcome.reg)[3, 3])
  NDE = outcome.Zcoef
  NIE = outcome.Mcoef*mediator.Zcoef
  NDE.se = outcome.Zse
  NIE.se = sqrt(outcome.Mse^2*mediator.Zcoef^2 + outcome.Mcoef^2*mediator.Zse^2)
  res = matrix(c(NDE, NIE, NDE.se, NIE.se, NDE/NDE.se, NIE/NIE.se), 2, 3)
  rownames(res) = c("NDE", "NIE"); colnames(res) = c("est", "se", "t")
  res
}
Z = jobsdata$treat; M = jobsdata$job_seek; Y = jobsdata$depress2
getX = lm(treat ~ econ_hard + depress1 + sex + age + occp + marital + nonwhite + educ + income, data = jobsdata)
X = model.matrix(getX)[, -1]
print(round(BKmediation(Z, M, Y, X), 3))
cat("n =", nrow(jobsdata), "\n")
