# C12 补充：处理与中介变量有交互时，Baron-Kenny 法、中介公式与受控直接效应
# 模拟数据：二分类处理 Z、二分类中介 M、连续结局 Y、一个协变量 X
# 在卷目录下运行：Rscript code/C12_interaction.R
set.seed(27)
n <- 1e6
expit <- function(u) 1 / (1 + exp(-u))
X  <- rnorm(n)
Z  <- rbinom(n, 1, expit(0.3 * X))
uM <- runif(n)
Mz <- function(z) as.integer(uM < expit(-0.5 + 1.2 * z + 0.5 * X))   # M(z)，两种 z 共用 uM
eY <- rnorm(n)
Yzm <- function(z, m) 1 + 0.5 * z + 1.0 * m + 0.8 * z * m + 0.5 * X + eY
M0 <- Mz(0); M1 <- Mz(1)
M  <- ifelse(Z == 1, M1, M0)
Y  <- Yzm(Z, M)

# 真值（由全部潜在结局直接计算）
truth <- c(
  TE   = mean(Yzm(1, M1) - Yzm(0, M0)),
  NDE  = mean(Yzm(1, M0) - Yzm(0, M0)),
  NIE  = mean(Yzm(1, M1) - Yzm(1, M0)),
  CDE0 = mean(Yzm(1, 0) - Yzm(0, 0)),
  CDE1 = mean(Yzm(1, 1) - Yzm(0, 1)))

# Baron-Kenny 法：两个不含交互项的线性模型
bm <- coef(lm(M ~ Z + X)); by <- coef(lm(Y ~ Z + M + X))
bk <- c(TE = unname(by["Z"] + by["M"] * bm["Z"]), NDE = unname(by["Z"]),
        NIE = unname(by["M"] * bm["Z"]), CDE0 = unname(by["Z"]), CDE1 = unname(by["Z"]))

# 中介公式（定理 27.1）：结局模型含 Z*M 交互项，中介模型用 logistic 回归
fy <- lm(Y ~ Z * M + X); fm <- glm(M ~ Z + X, family = binomial)
mu <- function(z, m) predict(fy, data.frame(Z = z, M = m, X = X))
pM <- function(z) predict(fm, data.frame(Z = z, X = X), type = "response")
EYzMz <- function(z, zp) mean(mu(z, 1) * pM(zp) + mu(z, 0) * (1 - pM(zp)))  # E{Y(z, M(z'))}
mf <- c(TE = EYzMz(1, 1) - EYzMz(0, 0), NDE = EYzMz(1, 0) - EYzMz(0, 0),
        NIE = EYzMz(1, 1) - EYzMz(1, 0),
        CDE0 = mean(mu(1, 0) - mu(0, 0)), CDE1 = mean(mu(1, 1) - mu(0, 1)))

res <- data.frame(effect = names(truth), truth = truth, bk = bk, mf = mf)
cat(sprintf("模拟 %d 人；Pr{M(0)=1} = %.3f，Pr{M(1)=1} = %.3f\n", n, mean(M0), mean(M1)))
cat("结局模型的交互项系数 theta3 =", round(coef(fy)["Z:M"], 3), "\n")
print(data.frame(效应 = res$effect, 真值 = round(res$truth, 3),
                 BaronKenny = round(res$bk, 3), 中介公式 = round(res$mf, 3)), row.names = FALSE)
dir.create("code/data", showWarnings = FALSE)
write.csv(res, "code/data/C12_interaction.csv", row.names = FALSE)
