# C05 复现：Ding 第 17 章例 17.1、17.2 的 E 值（在卷目录下运行：Rscript code/C05_evalue.R）
# NCHS2003.txt 为 Ding 在 Harvard Dataverse 公开的数据（doi:10.7910/DVN/ZX3VEV，file id 7440258，约 100 MB），运行时下载；
# 已下载过的可用环境变量 DING_DATA 指向所在目录。
dd <- Sys.getenv("DING_DATA", tempdir())
get <- function(f, id) { p <- file.path(dd, f)
  if (!file.exists(p)) download.file(paste0("https://dataverse.harvard.edu/api/access/datafile/", id, "?format=original"), p, quiet = TRUE, mode = "wb")
  p }
evalue <- function(rr) rr + sqrt(rr * (rr - 1))
cat("== 例 17.1（吸烟与肺癌）\n")
p1 <- 397 / (397 + 78557); p0 <- 51 / (51 + 108778); rr <- p1 / p0
se <- sqrt(1/397 + 1/51 - 1/(397 + 78557) - 1/(51 + 108778)); lower <- exp(log(rr) - 1.96 * se)
print(c(rr = rr, lower = lower, E_rr = evalue(rr), E_lower = evalue(lower)), digits = 7)
cat("\n== 例 17.2（NCHS 2003：高龄产妇与早产）\n")
NCHS2003 <- read.table(get("NCHS2003.txt", 7440258), header = TRUE, sep = "\t")
cat("样本量", nrow(NCHS2003), "；早产比例", round(mean(NCHS2003$PTbirth), 4), "\n")
y_logit <- glm(PTbirth ~ ageabove35 + mar + smoking + drinking + somecollege +
                 hispanic + black + nativeamerican + asian, data = NCHS2003, family = binomial)
log_or <- summary(y_logit)$coef[2, 1:2]
est <- exp(log_or[1]); lower.ci <- exp(log_or[1] - 1.96 * log_or[2])
print(c(OR = unname(est), E_OR = unname(evalue(est)), lower = unname(lower.ci), E_lower = unname(evalue(lower.ci))), digits = 7)
# 补充：结局不罕见时，VanderWeele 与 Ding（2017）建议先用 sqrt(OR) 近似 RR 再算 E 值
cat("\n== 补充：按常见结局用 sqrt(OR) 近似 RR\n")
print(c(RR_approx = unname(sqrt(est)), E = unname(evalue(sqrt(est))), lower = unname(sqrt(lower.ci)), E_lower = unname(evalue(sqrt(lower.ci)))), digits = 4)
