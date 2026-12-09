# M05：T-learner、DR-learner、R-learner 的比较（Wager 第 4 章数值例子；lasso，2555 维样条基）
# 倾向评分 e(X) = plogis(k (X2 + X3))：k = 1 为书中的设定，k = 0 为随机试验
suppressMessages({library(glmnet); library(splines); library(parallel)}); LR <- .005   # 最小 λ 与最大 λ 之比；默认 1e-4 时很慢
 RNGkind("L'Ecuyer-CMRG"); set.seed(404)
N <- 4000; NT <- 2000; REP <- as.integer(Sys.getenv("REP", "48")); J <- as.integer(Sys.getenv("JOBS", "4"))
tau <- function(x) as.numeric(x[, 2] + x[, 3] >= 0)
gen <- function(n, k) { x <- matrix(rnorm(n * 10), n); w <- rbinom(n, 1, plogis(k * (x[, 2] + x[, 3])))
  list(x = x, w = w, y = 2 * log(1 + exp(x[, 1] + x[, 2] + x[, 3])) + w * tau(x) + rnorm(n)) }
basis <- function(x, B = NULL) {            # 每个变量 7 个自然样条基，再加全部二阶乘积：70 + 2485 = 2555
  if (is.null(B)) B <- lapply(1:10, function(j) ns(x[, j], df = 7))
  Z <- do.call(cbind, lapply(1:10, function(j) predict(B[[j]], x[, j]))); ij <- which(upper.tri(diag(70), TRUE), arr.ind = TRUE)
  list(B = B, P = cbind(Z, Z[, ij[, 1]] * Z[, ij[, 2]])) }
# lasso 的折外预测：训练子集内用交叉验证的留出预测，子集外直接预测
cf_lasso <- function(P, y, s = rep(TRUE, length(y)), fam = "gaussian") { f <- cv.glmnet(P[s, ], y[s], family = fam, nfolds = 5, keep = TRUE, nlambda = 60, lambda.min.ratio = LR)
  h <- numeric(length(y)); pv <- f$fit.preval[, which(f$lambda == f$lambda.min)]
  h[s] <- if (fam == "binomial") plogis(pv) else pv   # glmnet 5.0 的留出预测在线性预测值尺度上
  if (any(!s)) h[!s] <- predict(f, P[!s, ], s = "lambda.min", type = "response"); list(f = f, h = h) }
one <- function(k) { d <- gen(N, k); b <- basis(d$x); P <- b$P; t <- gen(NT, k); Q <- basis(t$x, b$B)$P; w <- d$w; y <- d$y
  pr <- function(f) as.numeric(predict(f, Q, s = "lambda.min"))
  m1 <- cf_lasso(P, y, w == 1); m0 <- cf_lasso(P, y, w == 0); m <- cf_lasso(P, y); e <- pmin(pmax(cf_lasso(P, w, fam = "binomial")$h, .01), .99)
  Tl <- pr(m1$f) - pr(m0$f)
  phi <- m1$h - m0$h + (y - ifelse(w == 1, m1$h, m0$h)) * (w / e - (1 - w) / (1 - e))
  DR <- pr(cv.glmnet(P, phi, nfolds = 5, nlambda = 60, lambda.min.ratio = LR))
  R <- pr(cv.glmnet(P, (y - m$h) / (w - e), weights = (w - e)^2, nfolds = 5, nlambda = 60, lambda.min.ratio = LR))
  list(s = t$x[, 2] + t$x[, 3], true = tau(t$x), est = cbind(T = Tl, DR = DR, R = R), p = ncol(P)) }
K <- c(0, .5, 1, 1.5); jobs <- expand.grid(r = 1:REP, k = K)
res <- mclapply(seq_len(nrow(jobs)), function(i) tryCatch(one(jobs$k[i]), error = function(e) conditionMessage(e)), mc.cores = J, mc.preschedule = FALSE)
ok <- sapply(res, is.list); cat("失败", sum(!ok), " 维数", res[[which(ok)[1]]]$p, "\n"); if (any(!ok)) print(unique(unlist(res[!ok])))
br <- c(-Inf, seq(-3, 3, .5), Inf); L <- do.call(rbind, lapply(which(ok), function(i) { a <- res[[i]]
  data.frame(k = jobs$k[i], r = jobs$r[i], method = colnames(a$est), rmse = sqrt(colMeans((a$est - a$true)^2)), bias = colMeans(a$est - a$true),
    gap = colMeans(a$est[a$s > 0, ]) - colMeans(a$est[a$s <= 0, ])) }))
print(aggregate(cbind(rmse, bias, gap) ~ method + k, L, function(v) round(c(mean(v), sd(v) / sqrt(length(v))), 3)))
write.csv(L, "code/data/M05_learners.csv", row.names = FALSE)
i <- which(ok & jobs$k == 1)[1]; a <- res[[i]]; write.csv(data.frame(s = a$s, true = a$true, a$est), "code/data/M05_learners_one.csv", row.names = FALSE)
