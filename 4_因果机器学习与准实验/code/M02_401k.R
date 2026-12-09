# M02：401(k) 参与资格对净金融资产的效应（CML 表 9.3）。重复 20 次随机分折，报告中位数
source("code/M02_dml.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(123)
d0 <- read.csv("../src/ext/CML_nb/401k.csv"); v <- c("age", "inc", "educ", "fsize", "male", "marr", "twoearn", "db", "pira", "hown")
x <- d0[v]; y <- d0$net_tfa; d <- d0$e401; s <- function(z) z / max(abs(z))
xl <- data.frame(poly(s(x$age), 6), poly(s(x$inc), 8), poly(s(x$educ), 4), poly(s(x$fsize), 2), x[5:10]); names(xl) <- make.names(names(xl), unique = TRUE)
cat("n =", nrow(x), " 不调整的差：", mean(y[d == 1]) - mean(y[d == 0]), " SE", sqrt(var(y[d == 1]) / sum(d) + var(y[d == 0]) / sum(1 - d)), "\n")
J <- as.integer(Sys.getenv("JOBS", "4")); S <- 20
R <- mclapply(1:S, function(i) { P <- crossfit(y, d, x, xl); c(summarise(y, d, P), list(m = P$boost[, "m"])) }, mc.cores = J)
for (w in c("PLM", "IRM")) { A <- simplify2array(lapply(R, `[[`, w)); med <- apply(A, 1:2, median)
  # 综合标准误：sqrt(median(se^2 + (est - med)^2))
  for (j in colnames(med)) med["se", j] <- sqrt(median(A["se", j, ]^2 + (A["est", j, ] - med["est", j])^2))
  cat("==", w, "\n"); print(round(med, 3)); cat("分折之间估计值的范围：\n"); print(round(apply(A["est", , ], 1, range)))
  write.csv(med, sprintf("code/data/M02_401k_%s.csv", w)) }
write.csv(data.frame(d = d, m = R[[1]]$m), "code/data/M02_401k_ps.csv", row.names = FALSE)
