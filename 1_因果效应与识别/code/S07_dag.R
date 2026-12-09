# 第 7 章：后门准则与前门公式（在卷目录下运行：Rscript code/S07_dag.R）
suppressPackageStartupMessages(library(dagitty))
# 图 7.1 至图 7.6；U、U1、U2 未测量（latent）
g <- list(
  "7.1" = "dag{L->A L->Y A->Y}",
  "7.2" = "dag{U[latent] U->L U->Y L->A A->Y}",
  "7.3" = "dag{U[latent] U->L U->A L->Y A->Y}",
  "7.4" = "dag{U1[latent] U2[latent] U1->L U1->Y U2->L U2->A A->Y}",
  "7.5" = "dag{U1[latent] U2[latent] U1->L U1->Y U2->L U2->A L->A A->Y}",
  "7.6" = "dag{U1[latent] U2[latent] U1->L U1->L1 L1->Y U2->L U2->L2 L2->A L->A A->Y}")
for (n in names(g)) {
  s <- adjustmentSets(dagitty(g[[n]]), "A", "Y", type = "minimal")
  txt <- if (length(s) == 0) "不存在" else paste(sapply(s, function(x) paste0("{", paste(x, collapse = ","), "}")), collapse = "  ")
  cat("图", n, " 最小充分调整集：", txt, "\n")
}
cat("图 7.4 调整 L 是否满足后门准则：", isAdjustmentSet(dagitty(g[["7.4"]]), "L", "A", "Y"), "\n")

# 图 7.14：前门公式
set.seed(7); n <- 1e6
U <- rbinom(n, 1, .5)
A <- rbinom(n, 1, .2 + .6 * U)
M <- rbinom(n, 1, .1 + .7 * A)
Y <- rbinom(n, 1, .1 + .2 * M + .4 * U)          # A 只通过 M 起作用：.7 * .2 = .14
crude <- mean(Y[A == 1]) - mean(Y[A == 0])
front <- function(a) sum(sapply(0:1, function(m)
  mean(M[A == a] == m) * sum(sapply(0:1, function(k) mean(Y[M == m & A == k]) * mean(A == k)))))
cat(sprintf("真值 0.140  未调整 %.3f  前门公式 %.3f\n", crude, front(1) - front(0)))
