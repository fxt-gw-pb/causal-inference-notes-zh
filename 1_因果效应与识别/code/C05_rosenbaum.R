# C05 复现：Ding 19.3 节 Rosenbaum 敏感性分析（在卷目录下运行：Rscript code/C05_rosenbaum.R）
# cps1re74.csv 为 Ding 在 Harvard Dataverse 公开的数据（doi:10.7910/DVN/ZX3VEV，file id 7440281），运行时下载。
suppressMessages({ library(Matching); library(sensitivitymv); library(sensitivitymw) })
dd <- Sys.getenv("DING_DATA", tempdir())
p <- file.path(dd, "cps1re74.csv")
if (!file.exists(p)) download.file("https://dataverse.harvard.edu/api/access/datafile/7440281?format=original", p, quiet = TRUE, mode = "wb")
dat <- read.table(p, header = TRUE)
dat$u74 <- as.numeric(dat$re74 == 0); dat$u75 <- as.numeric(dat$re75 == 0)
y <- dat$re78; z <- dat$treat
x <- as.matrix(dat[, c("age", "educ", "black", "hispan", "married", "nodegree", "re74", "re75", "u74", "u75")])
matchest <- Match(Y = y, Tr = z, X = x)
ytreated <- y[matchest$index.treated]; ycontrol <- y[matchest$index.control]
datamatched <- cbind(ytreated, ycontrol)
tau <- ytreated - ycontrol
cat("匹配对数", nrow(datamatched), "；平均差", round(mean(tau), 1), "\n")
# 图 19.1：T = sum S_i |tau_i|，S_i iid Bernoulli(Gamma/(1+Gamma)) 的最坏情形分布（模拟）
set.seed(2023); tobs <- sum((tau > 0) * abs(tau)); B <- 1e4
for (G in c(1, 1.1, 1.3)) {
  Tsim <- replicate(B, sum(rbinom(length(tau), 1, G / (1 + G)) * abs(tau)))
  cat(sprintf("Gamma = %.1f：模拟 p = %.3f\n", G, mean(Tsim >= tobs)))
}
Gamma <- seq(1, 1.4, 0.001)
Pvalue <- sapply(Gamma, function(g) senmw(datamatched, gamma = g, method = "t")$pval)
cat("senmw：p 首次 >= 0.05 时 Gamma =", Gamma[which(Pvalue >= 0.05)[1]], "\n")
write.csv(data.frame(Gamma = Gamma, p = Pvalue), "code/data/C05_lalonde_gamma.csv", row.names = FALSE)
data(erpcp)
G2 <- seq(1, 5, 0.005)
P2 <- sapply(G2, function(g) senmw(erpcp, gamma = g, method = "t")$pval)
cat("erpcp：", nrow(erpcp), "对；p 首次 >= 0.05 时 Gamma =", G2[which(P2 >= 0.05)[1]], "\n")
data(lead250)
G3 <- seq(1, 2.5, 0.001)
P3 <- sapply(G3, function(g) senmw(lead250, gamma = g, method = "t")$pval)
cat("lead250：", nrow(lead250), "对；p 首次 >= 0.05 时 Gamma =", G3[which(P3 >= 0.05)[1]], "\n")
# 补充：Rosenbaum 与 Silber（2009）的放大公式 Gamma = (Lambda*Delta + 1)/(Lambda + Delta)，取 Lambda = Delta 时解出
amp <- function(G) G + sqrt(G^2 - 1)
cat("Lambda = Delta 时：LaLonde", round(amp(1.233), 3), "；erpcp", round(amp(3.805), 3), "；lead250", round(amp(1.872), 3), "\n")
