# C01 复现：Ding 第 1 章的四个例子（在卷目录下运行：Rscript code/C01_check.R）
# LaLonde 观察数据（cps1re74.csv）与简历试验（resume.csv）用 Ding 在 Harvard Dataverse 公开的原始文件
# （doi:10.7910/DVN/ZX3VEV），运行时下载到临时目录；肾结石为原书的 2x2x2 表；伯克利录取为 R 自带数据。
dv <- function(id, f) { p <- file.path(tempdir(), f)
  if (!file.exists(p)) download.file(sprintf("https://dataverse.harvard.edu/api/access/datafile/%d?format=original", id), p, quiet = TRUE)
  p }
dat <- read.table(dv(7440281, "cps1re74.csv"), header = TRUE)
dat$u74 <- as.numeric(dat$re74 == 0); dat$u75 <- as.numeric(dat$re75 == 0)
cat("== LaLonde：", nrow(dat), "人，处理组", sum(dat$treat), "人\n")
print(round(rbind(控制全部协变量 = summary(lm(re78 ~ ., data = dat))$coef[2, ],
                  不控制协变量 = summary(lm(re78 ~ treat, data = dat))$coef[2, ]), 3))
cat("1974 年收入均值：处理组", round(mean(dat$re74[dat$treat == 1])), "，对照组", round(mean(dat$re74[dat$treat == 0])), "\n")

cat("\n== 简历试验\n")
resume <- read.csv(dv(7440245, "resume.csv"))
Alltable <- table(resume$race, resume$call); print(Alltable)
ft <- fisher.test(Alltable)
cat(sprintf("p = %.3e，OR = %.6f，95%% CI [%.6f, %.6f]\n", ft$p.value, ft$estimate, ft$conf.int[1], ft$conf.int[2]))

cat("\n== 肾结石\n")
ks <- array(c(81, 234, 6, 36, 192, 55, 71, 25), c(2, 2, 2),
            dimnames = list(Z = c("1", "0"), Y = c("1", "0"), X = c("小结石", "大结石")))
rd <- function(t) t[1, 1] / sum(t[1, ]) - t[2, 1] / sum(t[2, ])
rd.x <- apply(ks, 3, rd); n.x <- apply(ks, 3, sum); rd.all <- rd(apply(ks, c(1, 2), sum))
cat(sprintf("RD：全体 %.3f；小结石 %.3f；大结石 %.3f\n", rd.all, rd.x[1], rd.x[2]))
cat(sprintf("按结石大小标准化（权重 %d/%d 与 %d/%d）：%.3f\n", n.x[1], sum(n.x), n.x[2], sum(n.x), sum(rd.x * n.x / sum(n.x))))
pz <- apply(ks, c(1, 3), sum); psmall <- pz[, 1] / rowSums(pz)
cat(sprintf("小结石所占比例：处理 1 组 %.3f，处理 0 组 %.3f\n", psmall[1], psmall[2]))
write.csv(data.frame(Z = c(1, 1, 0, 0), X = c("small", "large", "small", "large"),
                     n = c(87, 263, 270, 80), succ = c(81, 192, 234, 55)), "code/data/C01_kidney.csv", row.names = FALSE)

cat("\n== 伯克利录取\n")
UCB <- aperm(UCBAdmissions, c(2, 1, 3))
risk.difference <- function(tb2) c(p.diff = tb2[1, 1] / sum(tb2[1, ]) - tb2[2, 1] / sum(tb2[2, ]), pv = chisq.test(tb2)$p.value)
print(signif(risk.difference(apply(UCB, c(1, 2), sum)), 7))
print(round(sapply(1:6, function(d) risk.difference(UCB[, , d])), 2))
