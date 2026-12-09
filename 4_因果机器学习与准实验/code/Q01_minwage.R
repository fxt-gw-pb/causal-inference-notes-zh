# Q01：最低工资例子（CML 16.4 节）。(1) 复现表 16.2、16.3 的几行；(2) 102 个处理县都在伊利诺伊州，用各州的安慰剂检验评价不确定性
set.seed(772023); d <- read.csv("../src/ext/CML_nb/minwage_data.csv", row.names = 1); d <- d[d$G == 0 | d$G > 2001, ]; b <- d[d$year == 2001, c("id", "lemp", "lpop", "lavg_pay")]; names(b)[-1] <- paste0(names(b)[-1], ".0")
p <- merge(d[d$year == 2003, c("id", "state_name", "G", "region", "lemp")], b, by = "id"); p$rnum <- p$region; p$region <- factor(p$region)
mk <- function(yr) { z <- merge(p, setNames(d[d$year == yr, c("id", "lemp")], c("id", "y")), by = "id"); z$dy <- z$y - z$lemp; z[z$G == 2004 | z$G == 0 | z$G > max(yr, 2003), ] }
fB <- dy ~ region + lemp.0 + lpop.0 + lavg_pay.0; fE <- dy ~ region * (lemp.0 + lpop.0 + lavg_pay.0)
dml <- function(z, f, g, bug = FALSE, K = 5) { n <- nrow(z); z$D <- as.numeric(z$G == 2004); k <- sample(rep(1:K, length = n)); m <- h <- q <- numeric(n)
  for (j in 1:K) { a <- z[k != j, ]; t <- k == j; q[t] <- mean(a$D); m[t] <- predict(glm(update(f, D ~ .), binomial, a), z[t, ], type = "response"); h[t] <- if (bug) predict(lm(update(g, D ~ .), a), z[t, ]) else predict(lm(g, a[a$D == 0, ]), z[t, ]) }
  m <- pmin(m, .95); s <- (z$D - m) / (q * (1 - m)) * (z$dy - h); e <- mean(s) / mean(z$D / q); psi <- (s - z$D / q * e) / mean(z$D / q); c(rmseY = sqrt(mean((z$dy - h)[z$D == 0]^2)), att = e, se = sqrt(mean(psi^2) / n)) }
Y <- c(2002, 2004:2007); cat("处理县所在的州："); print(table(p$state_name[p$G == 2004]))
R <- 20; rep_ <- function(z, f, g, bug = FALSE) rowMeans(suppressWarnings(sapply(1:R, function(i) dml(z, f, g, bug))))                          # 20 次随机划分取平均
num <- function(f) as.formula(gsub("region", "rnum", deparse1(f)))                                              # 原代码把地区编号 1–4 当作连续变量
for (nm in c("无协变量", "Basic（原代码，地区为连续变量）", "Basic（地区为哑变量）", "Expansion（原代码）", "Expansion（改正因变量）", "Expansion（再改为哑变量）")) print(cbind(方法 = nm, 年 = Y, as.data.frame(round(t(sapply(Y, function(y) { z <- mk(y)
  switch(nm, "无协变量" = rep_(z, dy ~ 1, dy ~ 1), "Basic（原代码，地区为连续变量）" = rep_(z, num(fB), num(fB)), "Basic（地区为哑变量）" = rep_(z, fB, fB), "Expansion（原代码）" = rep_(z, num(fE), num(fE), TRUE), "Expansion（改正因变量）" = rep_(z, num(fE), num(fE)), "Expansion（再改为哑变量）" = rep_(z, fE, fE)) })), 4))), row.names = FALSE)
# 安慰剂：把每个在该年仍未处理的州依次当作处理州，用其余未处理的州作对照（去掉伊利诺伊州）；结局回归调整
att <- function(z, s, f) { t <- z$state_name == s; if (!all(z$region[t] %in% z$region[!t])) return(NA); mean(z$dy[t] - predict(lm(f, z[!t, ]), z[t, ])) }
S <- do.call(rbind, lapply(Y, function(y) { z <- mk(y); c0 <- z[z$G != 2004, ]; st <- names(which(table(c0$state_name) >= 15)); rbind(data.frame(year = y, state = "Illinois", nc = 102, raw = att(z, "Illinois", dy ~ 1), adj = att(z, "Illinois", fB)),
  data.frame(year = y, state = st, nc = as.integer(table(c0$state_name)[st]), raw = sapply(st, function(s) att(c0, s, dy ~ 1)), adj = sapply(st, function(s) att(c0, s, fB)))) })); write.csv(S, "code/data/Q01_placebo.csv", row.names = FALSE)
for (y in Y) { q <- S[S$year == y & !is.na(S$adj), ]; i <- q$state == "Illinois"; cat(y, " 州数", sum(!i), " 伊利诺伊", round(q$adj[i], 3), " 安慰剂 SD", round(sd(q$adj[!i]), 3), " 双侧 P =", round(mean(abs(q$adj) >= abs(q$adj[i])), 3), " | 未调整", round(q$raw[i], 3), round(sd(q$raw[!i]), 3), round(mean(abs(q$raw) >= abs(q$raw[i])), 3), "\n") }
