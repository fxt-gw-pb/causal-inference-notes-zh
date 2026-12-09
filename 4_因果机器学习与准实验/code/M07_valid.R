# M07：反复随机划分，看 CATE 模型的验证指标怎样变动（CML 15.3 节）。60% 训练因果森林，40% 验证
suppressMessages({library(grf); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(153); J <- as.integer(Sys.getenv("JOBS", "4")); REP <- as.integer(Sys.getenv("REP", "200")); NT <- as.integer(Sys.getenv("NT", "2000"))
val <- function(X, y, w, i) { n <- length(y); set.seed(i); tr <- sample(n, round(.6 * n)); te <- setdiff(1:n, tr)
  cf <- causal_forest(X[tr, ], y[tr], w[tr], num.trees = NT, num.threads = 1, seed = i); t0 <- predict(cf)$predictions; t1 <- predict(cf, X[te, ], num.threads = 1)$predictions
  ce <- causal_forest(X[te, ], y[te], w[te], num.trees = NT, num.threads = 1, seed = i + 1e4); s <- as.numeric(get_scores(ce))     # 验证集内袋外估计多余函数，得到正交信号
  z <- t1 - mean(t1); b <- coef(lm(s ~ z)); r <- s - b[1] - b[2] * z; se <- sqrt(sum(z^2 * r^2) * length(s) / (length(s) - 2)) / sum(z^2)
  g <- findInterval(t1, quantile(t0, 1:3 / 4)) + 1; G <- sapply(1:4, function(k) c(mean(s[g == k]), sd(s[g == k]) / sqrt(sum(g == k)), mean(t1[g == k]), mean(g == k)))
  cal <- sum(G[4, ] * abs(G[1, ] - G[3, ])); base <- sum(G[4, ] * abs(G[1, ] - mean(s))); a <- rank_average_treatment_effect.fit(s, t1, target = "AUTOC", R = 200); q <- rank_average_treatment_effect.fit(s, t1, target = "QINI", R = 200)
  list(m = c(b1 = unname(b[2]), b1se = se, autoc = a$estimate, autocse = a$std.err, qini = q$estimate, qinise = q$std.err, calscore = 1 - cal / base, ate = mean(s), top = G[1, 4], bottom = G[1, 1]), G = data.frame(g = 1:4, est = G[1, ], se = G[2, ], pred = G[3, ], p = G[4, ]), toc = a$TOC) }
run <- function(nm, X, y, w) { r <- mclapply(1:REP, function(i) tryCatch(val(X, y, w, i), error = function(e) conditionMessage(e)), mc.cores = J); ok <- sapply(r, is.list); if (!all(ok)) print(unique(unlist(r[!ok]))); r <- r[ok]; M <- as.data.frame(t(sapply(r, `[[`, "m")))
  cat("\n==", nm, "n =", length(y), " 划分", nrow(M), "次\n"); print(round(sapply(M, quantile, c(.05, .25, .5, .75, .95)), 3))
  cat("beta1 单侧 P<0.05 的比例", mean(M$b1 / M$b1se > 1.645), "；AUTOC", mean(M$autoc / M$autocse > 1.645), "；Qini", mean(M$qini / M$qinise > 1.645), "；beta1 的 95% 区间包含 1 的比例", mean(abs(M$b1 - 1) < 1.96 * M$b1se), "\n")
  k <- which.min(abs(M$autoc / M$autocse - median(M$autoc / M$autocse))); cat("代表性划分", k, "\n"); print(r[[k]]$G); print(round(unlist(M[k, ]), 3))      # AUTOC 的 z 值居中的一次划分
  write.csv(M, sprintf("code/data/M07_%s_split.csv", nm), row.names = FALSE); write.csv(r[[k]]$G, sprintf("code/data/M07_%s_cal.csv", nm), row.names = FALSE); write.csv(r[[k]]$toc, sprintf("code/data/M07_%s_toc.csv", nm), row.names = FALSE) }
d <- read.csv("../src/ext/CML_nb/401k.csv"); d <- d[d$inc > 0, ]; run("401k", as.matrix(d[c("age", "inc", "educ", "fsize", "male", "marr", "twoearn", "db", "pira", "hown")]), d$net_tfa / 1e4, d$e401)
source("../common/code/prep_nhefs.R"); z <- nhefs.nmv; run("nhefs", cbind(sex = z$sex, race = z$race, age = z$age, educ = z$education, si = z$smokeintensity, sy = z$smokeyrs, ex = z$exercise, act = z$active, wt = z$wt71), z$wt82_71, z$qsmk)
