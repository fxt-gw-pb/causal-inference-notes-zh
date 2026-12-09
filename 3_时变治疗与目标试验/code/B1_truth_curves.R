# B1：把 SIM_TRUTH 导出成 CSV，供 supfig_B1.py 画真值曲线（在卷目录下运行）
source("../common/code/sim_longitudinal.R")
write.csv(SIM_TRUTH, "code/data/B1_truth.csv", row.names = FALSE)
