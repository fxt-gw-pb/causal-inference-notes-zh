# 第 9 章（在卷目录下运行：Rscript code/S09_dag.R）
suppressPackageStartupMessages(library(dagitty))
g <- list(
  "9.13" = "dag{L->A A->Y L->Y}",
  "9.14" = "dag{H[latent] H->L H->Y L->A A->Y}",
  "9.15" = "dag{U[latent] U->L U->A L->Y A->Y}",
  "9.16" = "dag{U[latent] H[latent] U->H U->A H->L H->Y A->Y}",
  "9.17" = "dag{U[latent] U->A U->L A->L L->Y A->Y}",
  "9.18" = "dag{U[latent] H[latent] U->A U->H A->H H->L H->Y A->Y}",
  "9.19" = "dag{U[latent] H[latent] U->A U->L A->H H->L H->Y A->Y}",
  "9.11" = "dag{L->Ls Ls->A A->Y L->Y}",
  "9.12" = "dag{U1[latent] U2[latent] U1->L U1->Y U2->L U2->Ls L->Ls Ls->A A->Y}")
for (n in names(g)) {
  s <- adjustmentSets(dagitty(g[[n]]), "A", "Y", type = "minimal")
  cat("图", n, "：", if (length(s)) paste(sapply(s, function(x) paste0("{", paste(x, collapse = ","), "}")), collapse = " ") else "不存在", "\n")
}
cat("图 9.12 只调整 L：", isAdjustmentSet(dagitty(g[["9.12"]]), "L", "A", "Y"), "\n")
# 细节要点 9.1：趋势反转
p <- rep(1/3, 3); r <- c(.10, .15, .40)                                   # A = 0, 1, 2 的人数比例和风险
M <- rbind(c(1, 0, 0), c(0, 1, 0), c(.9, 0, .1))                          # Pr[A* | A]：A = 2 的人九成报告为 0
n <- colSums(p * M); rs <- colSums(p * r * M) / n; a <- 0:2
cat("E[A*|A] =", M %*% a, "\nA* 的比例", round(n, 3), " 风险", round(rs, 3), "\n")
slope <- function(n, r) sum(n * (a - sum(n * a)) * r) / sum(n * (a - sum(n * a))^2)
cat("线性趋势：真实", slope(p, r), " 用 A*", round(slope(n, rs), 4), "\n")
# 9.3 节：表面上的效应修饰（L* = 0 者中一半 L = 1）
pa <- c(.6, .2); ry <- c(.05, .30); w1 <- pa / sum(pa); w0 <- (1 - pa) / sum(1 - pa)
cat("L*=0 层：接受治疗", sum(w1 * ry), " 未接受", round(sum(w0 * ry), 4), " RR", round(sum(w1 * ry) / sum(w0 * ry), 2), "\n")
