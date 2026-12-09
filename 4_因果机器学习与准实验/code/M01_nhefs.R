# M01：NHEFS 戒烟对体重变化，双重 lasso 与普通回归（协变量及全部两两交互）
source("../common/code/prep_nhefs.R"); library(hdm); library(sandwich); d <- nhefs.nmv
num <- c("age", "smokeintensity", "smokeyrs", "wt71"); for (v in num) d[[v]] <- as.numeric(scale(d[[v]]))
base <- "sex + race + factor(education) + factor(exercise) + factor(active)"
W0 <- model.matrix(as.formula(paste("~", base, "+", paste0(num, " + I(", num, "^2)", collapse = " + "))), d)[, -1]   # 书中协变量
W <- model.matrix(as.formula(paste("~ (", base, "+", paste(num, collapse = " + "), ")^2 +",
       paste0("I(", num, "^2) + I(", num, "^3)", collapse = " + "))), d)[, -1]                                     # 加全部两两交互与三次项
W <- W[, apply(W, 2, sd) > 0]; q <- qr(W); W <- W[, sort(q$pivot[seq_len(q$rank)])]
Y <- d$wt82_71; D <- d$qsmk; cat("n =", nrow(W), " 书中协变量列数 =", ncol(W0), " 扩展后 p =", ncol(W), "\n")
sh <- function(nm, f) { b <- coef(f)[[2]]; s <- sqrt(vcovHC(f, type = "HC1")[2, 2])
  cat(sprintf("%s: %.2f (%.2f)  [%.2f, %.2f]\n", nm, b, s, b - 1.96 * s, b + 1.96 * s)) }
sh("不调整", lm(Y ~ D)); sh("回归，书中协变量", lm(Y ~ D + W0)); sh("回归，全部扩展项", lm(Y ~ D + W))
ly <- rlasso(W, Y); ld <- rlasso(W, D)
cat("预测 Y 选中：", colnames(W)[ly$index], "\n预测 D 选中：", colnames(W)[ld$index], "\n")
ry <- as.numeric(ly$residuals); rd <- as.numeric(ld$residuals); sh("双重 lasso", lm(ry ~ rd))
u <- ly$index | ld$index; sh("双重选择", lm(Y ~ D + W[, u]))
