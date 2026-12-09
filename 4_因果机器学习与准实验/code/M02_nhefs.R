# M02：NHEFS 戒烟与体重变化，DML（PLM 与 IRM），20 次随机分折取中位数
source("code/M02_dml.R"); source("../common/code/prep_nhefs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(12)
z <- nhefs.nmv; x <- data.frame(sex = z$sex, race = z$race, age = z$age, educ = factor(z$education), si = z$smokeintensity, sy = z$smokeyrs,
  ex = factor(z$exercise), act = factor(z$active), wt = z$wt71); num <- c("age", "si", "sy", "wt")
xl <- data.frame(x, setNames(lapply(x[num], function(u) as.numeric(scale(u))^2), paste0(num, "2")))
y <- z$wt82_71; d <- z$qsmk
R <- mclapply(1:20, function(i) { P <- crossfit(y, d, x, xl); c(summarise(y, d, P), list(m = P$lasso[, "m"])) }, mc.cores = as.integer(Sys.getenv("JOBS", "4")))
for (w in c("PLM", "IRM")) { A <- simplify2array(lapply(R, `[[`, w)); med <- apply(A, 1:2, median)
  for (j in colnames(med)) med["se", j] <- sqrt(median(A["se", j, ]^2 + (A["est", j, ] - med["est", j])^2))
  cat("==", w, "\n"); print(round(med, 3)); write.csv(med, sprintf("code/data/M02_nhefs_%s.csv", w)) }
