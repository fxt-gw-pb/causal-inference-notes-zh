# 第 11 章：程序 11.1–11.3 的最短复现（数据取自官方代码）
A1 <- rep(1:0, each = 8)
Y1 <- c(200,150,220,110,50,180,90,170, 170,30,70,110,80,50,10,20)          # 图 11.1
A2 <- rep(1:4, each = 4)
Y2 <- c(110,80,50,40, 170,30,70,50, 110,50,180,130, 200,150,220,210)        # 图 11.2
A3 <- c(3,11,17,23,29,37,41,53,67,79,83,97,60,71,15,45)
Y3 <- c(21,54,33,101,85,65,157,120,111,200,140,220,230,217,11,190)          # 图 11.3

tapply(Y1, A1, mean); tapply(Y2, A2, mean)     # 样本均值
coef(lm(Y1 ~ A1))                              # 饱和模型：67.5 与 78.75
tapply(fitted(lm(Y2 ~ factor(A2))), A2, mean)  # 4 个参数、4 个均值，也饱和

m2 <- lm(Y3 ~ A3)                              # 2 参数
m3 <- lm(Y3 ~ A3 + I(A3^2))                    # 3 参数
cbind(coef(m2), confint(m2)); coef(m3)
ci90 <- function(m) predict(m, data.frame(A3 = 90), interval = "confidence")
ci90(m2); ci90(m3)                             # 216.9 (172.1, 261.6)；197.1 (142.8, 251.5)

# 窗口法：只用剂量 80–100 的人；核回归
w <- A3 >= 80 & A3 <= 100; sum(w)
predict(lm(Y3 ~ A3, subset = w), data.frame(A3 = 90))
for (h in c(5, 10, 20)) { k <- dnorm(A3 - 90, sd = h); cat("h =", h, " 核回归:", round(sum(k*Y3)/sum(k), 1), "\n") }

# 各人的结局对 E[Y|A=90] 估计值的权重：估计值 = sum(权重 * Y)
wt <- function(X, x0) drop(x0 %*% solve(crossprod(X)) %*% t(X))
W2 <- wt(cbind(1, A3), c(1, 90)); W3 <- wt(cbind(1, A3, A3^2), c(1, 90, 8100))
Wk <- dnorm(A3 - 90, sd = 10); Wk <- Wk / sum(Wk)
Ww <- rep(0, 16); Ww[w] <- wt(cbind(1, A3[w]), c(1, 90))
stopifnot(abs(sum(W2*Y3) - ci90(m2)[1]) < 1e-8, abs(sum(W3*Y3) - ci90(m3)[1]) < 1e-6)
write.csv(data.frame(A3, Y3, W2, W3, Ww, Wk), "code/data/S11_weights.csv", row.names = FALSE)

# 偏倚与方差：真实均值为曲线或直线时，两个模型对 E[Y|A=90] 的估计
set.seed(11)
sim <- function(f, R = 5000, sd = 40) {
  r <- t(replicate(R, { y <- f(A3) + rnorm(16, 0, sd)
    c(predict(lm(y ~ A3), data.frame(A3 = 90), interval = "confidence"),
      predict(lm(y ~ A3 + I(A3^2)), data.frame(A3 = 90), interval = "confidence")) }))
  tr <- f(90)
  sm <- function(k) c(bias = mean(r[,k]) - tr, sd = sd(r[,k]), rmse = sqrt(mean((r[,k]-tr)^2)), cover = mean(r[,k+1] < tr & tr < r[,k+2]))
  list(tab = rbind(two = sm(1), three = sm(4)), est = r[, c(1, 4)], truth = tr)
}
s1 <- sim(function(a) -7.4 + 4.1*a - 0.020*a^2); s2 <- sim(function(a) 24.5 + 2.14*a)
cat("真实关系为曲线，真值", s1$truth, "\n"); print(round(s1$tab, 3))
cat("真实关系为直线，真值", s2$truth, "\n"); print(round(s2$tab, 3))
write.csv(round(data.frame(curve2 = s1$est[,1], curve3 = s1$est[,2], line2 = s2$est[,1], line3 = s2$est[,2]), 2), "code/data/S11_sim.csv", row.names = FALSE)
