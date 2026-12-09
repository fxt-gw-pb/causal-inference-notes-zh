# NHEFS 数据的统一入口（所有 R 复现都 source 它，不要各自过滤，免得样本口径不一致）。
# 用法：在各卷目录下运行 Rscript code/S12_xxx.R，脚本开头写 source("../common/code/prep_nhefs.R")
# 得到：nhefs     全部 1629 名吸烟者（第 17 章生存分析用）
#       nhefs.nmv 1982 年体重不缺失的 1566 人（第 12–16 章体重变化用；cens 是删失指示）
local({
  here <- c("../common/data/nhefs/nhefs.csv", "common/data/nhefs/nhefs.csv")
  f <- here[file.exists(here)][1]
  if (is.na(f)) stop("请在卷目录或 因果推断译注版/ 下运行")
  d <- read.csv(f)
  d$cens <- as.integer(is.na(d$wt82))
  stopifnot(nrow(d) == 1629, sum(d$cens == 0) == 1566)
  assign("nhefs", d, envir = globalenv())
  assign("nhefs.nmv", d[d$cens == 0, ], envir = globalenv())
})
