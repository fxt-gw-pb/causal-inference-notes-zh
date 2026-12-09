# Q01：最低工资数据的交错采用分析。双向固定效应回归与 Callaway–Sant'Anna 估计（did 包），按州聚类
suppressMessages({library(did)}); set.seed(2021); options(width = 120)
d <- read.csv("../src/ext/CML_nb/minwage_data.csv", row.names = 1); d <- d[d$G == 0 | d$G > 2001, ]; d$st <- as.integer(factor(d$state_name)); d$W <- as.integer(d$G > 0 & d$year >= d$G); cat("县数", length(unique(d$id)), " 州数", length(unique(d$st)), " 各批县数"); print(table(d$G[d$year == 2003]))
# 双向固定效应：平衡面板，逐个去均值后回归
dm <- function(v) v - ave(v, d$id) - ave(v, d$year) + mean(v); y <- dm(d$lemp); w <- dm(d$W); b <- sum(w * y) / sum(w^2); e <- y - b * w; cl <- function(g) { G <- length(unique(g)); sqrt(G / (G - 1) * sum(rowsum(w * e, g)^2)) / sum(w^2) }
cat("TWFE", round(b, 4), " 标准误（按县）", round(cl(d$id), 4), "（按州）", round(cl(d$st), 4), "\n"); g <- w / sum(w^2); cat("处理单元格", sum(d$W), "，其中权重为负", sum(g[d$W == 1] < 0), " 负权重之和", round(sum(g[d$W == 1 & g < 0]), 4), "\n")
for (k in c("id", "st")) { a <- suppressWarnings(att_gt("lemp", "year", "id", "G", data = d, control_group = "notyettreated", base_period = "universal", bstrap = TRUE, cband = TRUE, biters = 2000, clustervars = unique(c("id", k)))); s <- aggte(a, "simple", na.rm = TRUE); v <- aggte(a, "dynamic", na.rm = TRUE)
  cat("聚类：", k, " 总体 ATT", round(s$overall.att, 4), " 标准误", round(s$overall.se, 4), "\n"); print(round(data.frame(e = v$egt, att = v$att.egt, se = v$se.egt), 4), row.names = FALSE); if (k == "st") write.csv(data.frame(e = v$egt, att = v$att.egt, se = v$se.egt, crit = v$crit.val.egt), "code/data/Q01_cs.csv", row.names = FALSE) }
