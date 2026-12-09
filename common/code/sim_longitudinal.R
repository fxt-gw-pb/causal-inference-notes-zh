# =============================================================================
# 卷三共用模拟数据：有真值的纵向数据（任务 B1，2026-12-07）
#
# 用法（在卷目录下运行的脚本里）：
#   source("../common/code/sim_longitudinal.R")
#   d  <- sim_longitudinal(n = 10000, K = 5)                     # 人—时段长表，生存结局
#   dw <- sim_longitudinal(n = 10000, K = 2, outcome = "continuous", format = "wide")
#   sim_true_value(K = 5, strategy = "always")                    # 查真值（下面的表）
#   sim_truth(function(k, L, Aprev, V, Anat) Aprev | L, K = 5)    # 任意策略现算真值（约 10 秒）
# 只用 base R；n = 10000、K = 12 生成一次不到 1 秒。
#
# -----------------------------------------------------------------------------
# 数据生成机制（时段 k = 0, 1, …, K-1；每个时段内的先后顺序 L_k → A_k → C_{k+1} → D_{k+1} → Y_{k+1}，
# 与 What If 第 21 章、Young 等（2020）的记号一致）
#
#   基线    V ~ Bernoulli(0.5)（已测，如性别）；U ~ N(0,1)（未测的体质，越大越差；只影响 L 和 Y，不影响 A、C、D）
#   L_k     病情指标异常（0/1）：logit = -1.0 + 1.5 L_{k-1} - 1.0 A_{k-1} + 1.0 U + 0.3 V      （L_{-1}=A_{-1}=0）
#           —— A_{k-1} → L_k 就是治疗—混杂反馈；U → L_k ← A_{k-1} 使 L_k 成为对撞点
#   A_k     治疗（0/1），开始与停用分开建模：
#             A_{k-1}=0（尚未用药）：logit P(A_k=1) = -2.0 + 2.0 L_k + 0.3 V      病情越重越可能开始用药
#             A_{k-1}=1（正在用药）：logit P(A_k=1) =  1.5 + 1.0 L_k            病情好转的人更可能停药
#   C_{k+1} 失访（0/1）：logit = -3.7 + 1.0 L_k - 0.3 A_k                         （censor = FALSE 时没有失访）
#   D_{k+1} 竞争事件（0/1，如其他原因死亡）：logit = -4.6 + 0.4 A_k + 0.5 L_k + 0.8 V （compete = TRUE 时才有）
#   Y_{k+1} 结局事件（0/1）：logit = -3.2 - 0.7 A_k + 0.8 L_k + 0.8 U + 0.3 V
#   连续结局（outcome = "continuous"，此时没有 D、Y 事件，只在随访末测一次）：
#           Y = 20 + 1.5 ΣA_k - 2.0 ΣL_k - 2.0 U + 1.0 V + ε，ε ~ N(0, 2^2)，求和到 K-1（Y 越大越健康）
#
#   scenario = "null"（g 零情形）：Y 事件式里 A、L 的系数、D 式里 A、L 的系数、连续 Y 式里 ΣA、ΣL 的系数都设为 0。
#   此时治疗仍然影响 L（反馈还在），但任何治疗策略对结局都没有作用：每个策略的真值相同。
#   这是第 20 章的情形：常规的回归调整 L_k 会给出不为 0 的“效应”。
#
#   各识别条件：给定已测历史 (V, L̄_k, Ā_{k-1})，A_k 与反事实结局独立（序贯可交换，U 不进治疗式）；
#   各概率都不为 0 或 1（正性）；失访只依赖已测的 L_k、A_k（随机缺失）；竞争事件只依赖已测的 V、L_k、A_k，
#   所以“消除竞争事件”的风险（risk_nocomp）用 compete = TRUE 的数据也能识别（把 D 当作删失再加权）。
#   实用正性：K 较大时“never”策略下一直 L_k = 1 的人，治疗权重可达 2^K 量级。
#
#   给第 21 章的提醒：治疗、失访、竞争事件的模型只含当期和上一期，按上面的 logit 式拟合就是正确设定，IP 加权无模型误设。
#   L、Y 受未测的 U 影响，边际掉 U 以后，观察数据中 L_k、Y_{k+1} 依赖整个既往历史，不再是“只看上一期”的 logistic；
#   参数 g 公式只用上一期建模会有设定偏倚（k = 0 的 L_0 要单独建模，L、Y 的模型宜加累积 L、累积 A 等历史摘要）。
#   要演示没有模型误设的 g 公式，用 K = 2 的非参数 g 公式（B1_check.R）。
#
# -----------------------------------------------------------------------------
# 内置策略（strategy）：
#   "always"   从时段 0 起一直用药            "never"    一直不用药
#   "dynamic"  第一次出现 L_k = 1 时开始用药，之后一直用（动态策略）
#   "grace"    宽限期 3 个时段：前 2 个时段按自然过程决定是否开始用药，到时段 2 仍未用药的此时开始；开始后一直用
#              （第 22 章宽限期策略的一种明确定义；grace 长度可在 sim_truth() 里改）
#   "natural"  自然过程（不干预治疗，只取消失访）
#   也可以给长为 K 的 0/1 向量（静态策略，如 c(1, 0)），或函数 function(k, L, Aprev, V, Anat)，
#   返回本时段的 A（Anat 是按观察数据的治疗模型抽出的“自然”取值，用来定义随机策略）。
#
# -----------------------------------------------------------------------------
# 真值：每个策略 4 × 10^6 人的蒙特卡罗（各策略用同一串随机数），取消失访。下表 SIM_TRUTH 由 sim_make_truth_table() 生成。
#   risk_total  到时段 K 末的累积风险 Pr[Y_K^g = 1]，竞争事件照常发生（总效应，compete = TRUE 的数据对应它）
#   risk_nocomp 没有竞争事件时的累积风险（compete = FALSE 的数据对应它；也是“消除竞争事件”的受控直接效应）
#   meanY       连续结局的均值 E[Y^g]（outcome = "continuous"、随访 K 个时段）
#   风险的蒙特卡罗标准误约 0.0002，meanY 约 0.004（策略间差值因共同随机数而更小）。各时段的数据生成机制与 K 无关，所以同一张表对 K = 1…12 都适用。
#
#   摘录（scenario = "effect"）：
#     K   策略      risk_total risk_nocomp  meanY        K   策略      risk_total risk_nocomp  meanY
#     2   always       0.0828      0.0871  22.291         5   always       0.1715      0.1877  25.266
#     2   never        0.1580      0.1636  18.976         5   never        0.3196      0.3400  16.165
#     2   dynamic      0.1082      0.1130  20.374         5   dynamic      0.2095      0.2263  21.607
#     2   grace        0.1222      0.1270  20.192         5   grace        0.2086      0.2242  22.876
#     2   natural      0.1234      0.1283  20.136         5   natural      0.2372      0.2548  20.616
#   scenario = "null" 时所有策略相同：K = 2 risk_total 0.1095、risk_nocomp 0.1123、meanY 20.497；
#                                     K = 5 risk_total 0.2337、risk_nocomp 0.2448、meanY 20.497。
# =============================================================================

SIM_PARS <- list(
  L = c(int = -1.0, Llag = 1.5, Alag = -1.0, U = 1.0, V = 0.3),
  A_start = c(int = -2.0, L = 2.0, V = 0.3),
  A_stay  = c(int = 1.5, L = 1.0),
  C = c(int = -3.7, L = 1.0, A = -0.3),
  D = c(int = -4.6, A = 0.4, L = 0.5, V = 0.8),
  Y = c(int = -3.2, A = -0.7, L = 0.8, U = 0.8, V = 0.3),
  Ycont = c(int = 20, sumA = 1.5, sumL = -2.0, U = -2.0, V = 1.0, sd = 2.0)
)

sim_pars <- function(scenario = c("effect", "null")) {
  scenario <- match.arg(scenario)
  p <- SIM_PARS
  if (scenario == "null") {
    p$Y[c("A", "L")] <- 0
    p$D[c("A", "L")] <- 0
    p$Ycont[c("sumA", "sumL")] <- 0
  }
  p
}

.sim_strategy <- function(strategy, K, grace = 3) {
  if (is.function(strategy)) return(strategy)
  if (is.numeric(strategy)) {
    stopifnot(length(strategy) >= K, all(strategy %in% 0:1))
    return(function(k, L, Aprev, V, Anat) rep(strategy[k + 1], length(L)))
  }
  switch(strategy,
    always  = function(k, L, Aprev, V, Anat) rep(1L, length(L)),
    never   = function(k, L, Aprev, V, Anat) rep(0L, length(L)),
    dynamic = function(k, L, Aprev, V, Anat) as.integer(Aprev == 1 | L == 1),
    grace   = function(k, L, Aprev, V, Anat) as.integer(Aprev == 1 | (k < grace - 1 & Anat == 1) | k >= grace - 1),
    natural = function(k, L, Aprev, V, Anat) Anat,
    stop("未知策略：", strategy))
}

# 核心：向量化地逐时段生成。每个时段对所有人都抽同样多的随机数（死亡、失访后也照抽，只是不输出），
# 所以不同策略之间是“共同随机数”，策略间差值的蒙特卡罗误差大幅降低。自定义策略里不要调用 runif() 等，否则打乱随机数的对齐。
.sim_core <- function(n, K, p, strategy = NULL, censor = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  V <- rbinom(n, 1, 0.5)
  U <- rnorm(n)
  eps <- rnorm(n)
  L <- A <- C <- D <- Y <- matrix(0L, n, K)
  Lprev <- Aprev <- integer(n)
  for (k in 0:(K - 1)) {
    j <- k + 1
    uL <- runif(n); uA <- runif(n); uC <- runif(n); uD <- runif(n); uY <- runif(n)
    Lk <- as.integer(uL < plogis(p$L["int"] + p$L["Llag"] * Lprev + p$L["Alag"] * Aprev + p$L["U"] * U + p$L["V"] * V))
    pA <- ifelse(Aprev == 1,
                 plogis(p$A_stay["int"] + p$A_stay["L"] * Lk),
                 plogis(p$A_start["int"] + p$A_start["L"] * Lk + p$A_start["V"] * V))
    Anat <- as.integer(uA < pA)
    Ak <- if (is.null(strategy)) Anat else {
      a <- as.integer(strategy(k, Lk, Aprev, V, Anat))
      if (!length(a) %in% c(1L, n) || anyNA(a)) stop("策略函数须返回长为 1 或 n 的 0/1 向量")
      rep_len(a, n)
    }
    L[, j] <- Lk; A[, j] <- Ak
    if (censor) C[, j] <- as.integer(uC < plogis(p$C["int"] + p$C["L"] * Lk + p$C["A"] * Ak))
    D[, j] <- as.integer(uD < plogis(p$D["int"] + p$D["A"] * Ak + p$D["L"] * Lk + p$D["V"] * V))
    Y[, j] <- as.integer(uY < plogis(p$Y["int"] + p$Y["A"] * Ak + p$Y["L"] * Lk + p$Y["U"] * U + p$Y["V"] * V))
    Lprev <- Lk; Aprev <- Ak
  }
  list(n = n, K = K, V = V, U = U, eps = eps, L = L, A = A, C = C, D = D, Y = Y, p = p)
}

# 连续结局：随访 K 个时段末的取值
.ycont <- function(s, K) {
  q <- s$p$Ycont
  q["int"] + q["sumA"] * rowSums(s$A[, 1:K, drop = FALSE]) + q["sumL"] * rowSums(s$L[, 1:K, drop = FALSE]) +
    q["U"] * s$U + q["V"] * s$V + q["sd"] * s$eps
}

#' 生成一份观察性数据
#' @param n 人数；K 时段数（1–12）
#' @param scenario "effect"（治疗有效）或 "null"（g 零情形）
#' @param outcome "survival"（离散时间生存结局）或 "continuous"（随访末的连续结局）
#' @param censor 是否有失访；compete 是否有竞争事件（只用于生存结局）
#' @param keep_U 是否输出未测变量 U（教学对照用，正常分析不能用）
#' @param format "long"（每人每时段一行）或 "wide"（每人一行）
#' 长表：C = 1 的那一行（本时段末失访）D、Y 为 NA（未观测到）；D = 1 的那一行 Y 为 NA（已不处于 Y 的风险中），
#'       估计 Y 的危险率时 glm 会自动去掉这些行，正是“竞争事件发生前”的原因别危险率。
#' 宽表（生存结局）按生存分析惯例：time 为离开随访的时段（1 起），C、D、Y 是互斥的离开原因（都为 0 表示随访到 K 末），
#'       可直接用 Surv(time, Y)；Y、D 不是随访末的累积状态，失访者的 Y = 0 只表示删失。
#' 宽表（连续结局）：time 为最后一个被观察的时段，C = 1 者 Y 为 NA。
sim_longitudinal <- function(n = 10000, K = 5, scenario = c("effect", "null"),
                             outcome = c("survival", "continuous"), censor = TRUE, compete = FALSE,
                             keep_U = FALSE, format = c("long", "wide"), seed = 2026) {
  scenario <- match.arg(scenario); outcome <- match.arg(outcome); format <- match.arg(format)
  stopifnot(K >= 1, K <= 12)
  s <- .sim_core(n, K, sim_pars(scenario), strategy = NULL, censor = censor, seed = seed)
  if (outcome == "continuous" || !compete) s$D[] <- 0L
  if (outcome == "continuous") s$Y[] <- 0L
  # 每人随访到哪个时段为止：失访、竞争事件、结局事件先发生者
  stop_k <- function(m) { i <- max.col(cbind(m, 1L), ties.method = "first"); i[i > K] <- NA; i }
  ends <- cbind(C = stop_k(s$C), D = stop_k(s$D), Y = stop_k(s$Y))
  last <- pmin(ends[, "C"], ends[, "D"], ends[, "Y"], K, na.rm = TRUE)   # 最后一个出现在数据里的时段（1 起）
  # 同一时段内先失访、再竞争事件、再结局事件
  cens <- !is.na(ends[, "C"]) & ends[, "C"] == last
  dth  <- !cens & !is.na(ends[, "D"]) & ends[, "D"] == last
  evt  <- !cens & !dth & !is.na(ends[, "Y"]) & ends[, "Y"] == last
  id <- rep(seq_len(n), last)
  k  <- sequence(last) - 1L
  idx <- cbind(id, k + 1L)
  long <- data.frame(id = id, k = k, V = s$V[id], L = s$L[idx], A = s$A[idx])
  long$Llag <- ifelse(k == 0, 0L, s$L[cbind(id, pmax(k, 1L))])
  long$Alag <- ifelse(k == 0, 0L, s$A[cbind(id, pmax(k, 1L))])
  is_last <- k + 1L == last[id]
  long$C <- as.integer(is_last & cens[id])
  if (outcome == "survival") {
    long$D <- ifelse(long$C == 1, NA, as.integer(is_last & dth[id]))
    long$Y <- ifelse(long$C == 1 | (!is.na(long$D) & long$D == 1), NA, as.integer(is_last & evt[id]))
    if (!compete) long$D <- NULL
  } else {
    yc <- .ycont(s, K)
    long$Y <- ifelse(is_last & !cens[id] & k == K - 1, round(yc[id], 3), NA)
  }
  if (keep_U) long$U <- round(s$U[id], 4)
  if (format == "long") return(long)
  # 宽表：每人一行；L0…、A0… 在失访或事件之后为 NA
  w <- data.frame(id = seq_len(n), V = s$V)
  for (j in 1:K) {
    w[[paste0("L", j - 1)]] <- ifelse(j <= last, s$L[, j], NA)
    w[[paste0("A", j - 1)]] <- ifelse(j <= last, s$A[, j], NA)
  }
  w$C <- as.integer(cens)
  if (outcome == "survival") {
    w$time <- last                        # 离开随访的时段（1 起）
    if (compete) w$D <- as.integer(dth)
    w$Y <- as.integer(evt)
  } else {
    w$time <- last
    w$Y <- ifelse(cens, NA, round(.ycont(s, K), 3))
  }
  if (keep_U) w$U <- round(s$U, 4)
  w
}

#' 任意策略的真值（蒙特卡罗，取消失访）；返回各时段末的 risk_total、risk_nocomp、meanY
#  n 大于 10^6 时分块（每块 10^6 人，种子 seed、seed+1、…），各策略用同样的种子，仍是共同随机数
sim_truth <- function(strategy, K = 12, scenario = c("effect", "null"), n = 1e6, seed = 7, grace = 3) {
  scenario <- match.arg(scenario)
  stopifnot(K >= 1, K <= 12, grace >= 1)
  f <- .sim_strategy(strategy, K, grace)
  sizes <- c(rep(1e6, n %/% 1e6), n %% 1e6); sizes <- sizes[sizes > 0]
  tot <- matrix(0, K, 3)
  for (b in seq_along(sizes)) {
    m <- sizes[b]
    s <- .sim_core(m, K, sim_pars(scenario), strategy = f, censor = FALSE, seed = seed + b - 1)
    alive_t <- alive_n <- rep(TRUE, m); ev_t <- ev_n <- 0
    for (j in 1:K) {
      d <- alive_t & s$D[, j] == 1
      y <- alive_t & !d & s$Y[, j] == 1
      ev_t <- ev_t + sum(y); alive_t <- alive_t & !d & !y
      yn <- alive_n & s$Y[, j] == 1
      ev_n <- ev_n + sum(yn); alive_n <- alive_n & !yn
      tot[j, ] <- tot[j, ] + c(ev_t, ev_n, sum(.ycont(s, j)))
    }
  }
  data.frame(K = 1:K, risk_total = tot[, 1] / n, risk_nocomp = tot[, 2] / n, meanY = tot[, 3] / n)
}

# 重新生成真值表（4 × 10^6 人、5 个策略、2 个情形，本机约 2 分钟）；结果粘贴到下面的 SIM_TRUTH
sim_make_truth_table <- function(n = 4e6) {
  res <- list()
  for (sc in c("effect", "null")) for (st in c("always", "never", "dynamic", "grace", "natural")) {
    tr <- sim_truth(st, K = 12, scenario = sc, n = n)
    res[[paste(sc, st)]] <- cbind(scenario = sc, strategy = st, tr)
  }
  out <- do.call(rbind, res); rownames(out) <- NULL
  out$risk_total <- round(out$risk_total, 4); out$risk_nocomp <- round(out$risk_nocomp, 4)
  out$meanY <- round(out$meanY, 3)
  out
}

SIM_TRUTH <- read.table(header = TRUE, text = "
scenario strategy  K risk_total risk_nocomp   meanY
effect   always    1     0.0450      0.0467  21.335
effect   always    2     0.0828      0.0871  22.291
effect   always    3     0.1159      0.1237  23.276
effect   always    4     0.1453      0.1571  24.270
effect   always    5     0.1715      0.1877  25.266
effect   always    6     0.1951      0.2162  26.264
effect   always    7     0.2166      0.2428  27.261
effect   always    8     0.2360      0.2676  28.259
effect   always    9     0.2537      0.2907  29.256
effect   always   10     0.2700      0.3126  30.254
effect   always   11     0.2851      0.3333  31.251
effect   always   12     0.2988      0.3527  32.249
effect   never     1     0.0836      0.0856  19.835
effect   never     2     0.1580      0.1636  18.976
effect   never     3     0.2211      0.2312  18.055
effect   never     4     0.2744      0.2895  17.113
effect   never     5     0.3196      0.3400  16.165
effect   never     6     0.3585      0.3844  15.216
effect   never     7     0.3924      0.4240  14.265
effect   never     8     0.4220      0.4591  13.314
effect   never     9     0.4481      0.4906  12.363
effect   never    10     0.4712      0.5191  11.412
effect   never    11     0.4919      0.5449  10.462
effect   never    12     0.5103      0.5684   9.511
effect   dynamic   1     0.0598      0.0616  20.332
effect   dynamic   2     0.1082      0.1130  20.374
effect   dynamic   3     0.1478      0.1561  20.632
effect   dynamic   4     0.1810      0.1934  21.059
effect   dynamic   5     0.2095      0.2263  21.607
effect   dynamic   6     0.2344      0.2559  22.243
effect   dynamic   7     0.2566      0.2831  22.944
effect   dynamic   8     0.2764      0.3080  23.694
effect   dynamic   9     0.2942      0.3309  24.482
effect   dynamic  10     0.3105      0.3524  25.300
effect   dynamic  11     0.3254      0.3727  26.142
effect   dynamic  12     0.3389      0.3915  27.004
effect   grace     1     0.0686      0.0705  20.240
effect   grace     2     0.1222      0.1270  20.192
effect   grace     3     0.1559      0.1639  20.964
effect   grace     4     0.1839      0.1956  21.898
effect   grace     5     0.2086      0.2242  22.876
effect   grace     6     0.2307      0.2507  23.868
effect   grace     7     0.2509      0.2755  24.864
effect   grace     8     0.2691      0.2986  25.861
effect   grace     9     0.2857      0.3201  26.858
effect   grace    10     0.3010      0.3405  27.855
effect   grace    11     0.3152      0.3599  28.853
effect   grace    12     0.3281      0.3781  29.850
effect   natural   1     0.0686      0.0705  20.240
effect   natural   2     0.1234      0.1283  20.136
effect   natural   3     0.1678      0.1764  20.199
effect   natural   4     0.2051      0.2180  20.374
effect   natural   5     0.2372      0.2548  20.616
effect   natural   6     0.2656      0.2882  20.896
effect   natural   7     0.2912      0.3191  21.195
effect   natural   8     0.3140      0.3475  21.505
effect   natural   9     0.3347      0.3736  21.822
effect   natural  10     0.3536      0.3982  22.141
effect   natural  11     0.3710      0.4212  22.463
effect   natural  12     0.3868      0.4427  22.785
null     always    1     0.0581      0.0591  20.497
null     always    2     0.1095      0.1123  20.497
null     always    3     0.1555      0.1606  20.497
null     always    4     0.1967      0.2046  20.497
null     always    5     0.2337      0.2448  20.497
null     always    6     0.2672      0.2819  20.497
null     always    7     0.2979      0.3163  20.497
null     always    8     0.3258      0.3481  20.497
null     always    9     0.3512      0.3775  20.497
null     always   10     0.3745      0.4049  20.497
null     always   11     0.3960      0.4305  20.497
null     always   12     0.4156      0.4543  20.497
null     never     1     0.0581      0.0591  20.497
null     never     2     0.1095      0.1123  20.497
null     never     3     0.1555      0.1606  20.497
null     never     4     0.1967      0.2046  20.497
null     never     5     0.2337      0.2448  20.497
null     never     6     0.2672      0.2819  20.497
null     never     7     0.2979      0.3163  20.497
null     never     8     0.3258      0.3481  20.497
null     never     9     0.3512      0.3775  20.497
null     never    10     0.3745      0.4049  20.497
null     never    11     0.3960      0.4305  20.497
null     never    12     0.4156      0.4543  20.497
null     dynamic   1     0.0581      0.0591  20.497
null     dynamic   2     0.1095      0.1123  20.497
null     dynamic   3     0.1555      0.1606  20.497
null     dynamic   4     0.1967      0.2046  20.497
null     dynamic   5     0.2337      0.2448  20.497
null     dynamic   6     0.2672      0.2819  20.497
null     dynamic   7     0.2979      0.3163  20.497
null     dynamic   8     0.3258      0.3481  20.497
null     dynamic   9     0.3512      0.3775  20.497
null     dynamic  10     0.3745      0.4049  20.497
null     dynamic  11     0.3960      0.4305  20.497
null     dynamic  12     0.4156      0.4543  20.497
null     grace     1     0.0581      0.0591  20.497
null     grace     2     0.1095      0.1123  20.497
null     grace     3     0.1555      0.1606  20.497
null     grace     4     0.1967      0.2046  20.497
null     grace     5     0.2337      0.2448  20.497
null     grace     6     0.2672      0.2819  20.497
null     grace     7     0.2979      0.3163  20.497
null     grace     8     0.3258      0.3481  20.497
null     grace     9     0.3512      0.3775  20.497
null     grace    10     0.3745      0.4049  20.497
null     grace    11     0.3960      0.4305  20.497
null     grace    12     0.4156      0.4543  20.497
null     natural   1     0.0581      0.0591  20.497
null     natural   2     0.1095      0.1123  20.497
null     natural   3     0.1555      0.1606  20.497
null     natural   4     0.1967      0.2046  20.497
null     natural   5     0.2337      0.2448  20.497
null     natural   6     0.2672      0.2819  20.497
null     natural   7     0.2979      0.3163  20.497
null     natural   8     0.3258      0.3481  20.497
null     natural   9     0.3512      0.3775  20.497
null     natural  10     0.3745      0.4049  20.497
null     natural  11     0.3960      0.4305  20.497
null     natural  12     0.4156      0.4543  20.497
")

#' 查真值：sim_true_value(5, "always")；measure 为 "risk_total"、"risk_nocomp" 或 "meanY"
sim_true_value <- function(K, strategy, scenario = "effect", measure = c("risk_nocomp", "risk_total", "meanY")) {
  measure <- match.arg(measure)
  r <- SIM_TRUTH[SIM_TRUTH$K == K & SIM_TRUTH$strategy == strategy & SIM_TRUTH$scenario == scenario, measure]
  if (length(r) != 1) stop("表里没有这个组合；用 sim_truth() 现算")
  r
}
