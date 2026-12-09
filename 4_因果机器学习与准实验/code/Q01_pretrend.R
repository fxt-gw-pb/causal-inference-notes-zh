# Q01：核对原书官方代码的两处问题。(1) 标准误没有减去 alpha*D/p；(2) 2002 年的安慰剂分析把 102 个处理县也放进了对照组（表 16.4）
set.seed(772023); d <- read.csv("../src/ext/CML_nb/minwage_data.csv", row.names = 1); d <- d[d$G == 0 | d$G > 2001, ]
b <- d[d$year == 2001, c("id", "lemp", "lpop", "lavg_pay")]; names(b)[-1] <- paste0(names(b)[-1], ".0"); p <- merge(d[d$year == 2003, c("id", "G", "region", "lemp")], b, by = "id")
mk <- function(yr, dup = FALSE) { z <- merge(p, setNames(d[d$year == yr, c("id", "lemp")], c("id", "y")), by = "id"); z$dy <- z$y - z$lemp; z <- z[z$G == 2004 | z$G == 0 | z$G > max(yr, 2003), ]; z$D <- as.numeric(z$G == 2004); if (dup) { e <- z[z$D == 1, ]; e$D <- 0; z <- rbind(z, e) }; z }
dml <- function(z, f, K = 5) { n <- nrow(z); k <- sample(rep(1:K, length = n)); m <- h <- q <- numeric(n)
  for (j in 1:K) { a <- z[k != j, ]; t <- k == j; q[t] <- mean(a$D); m[t] <- predict(glm(update(f, D ~ .), binomial, a), z[t, ], type = "response"); h[t] <- predict(lm(f, a[a$D == 0, ]), z[t, ]) }
  rd <- sqrt(mean((z$D - m)^2)); m <- pmin(m, .95); s <- (z$D - m) / (q * (1 - m)) * (z$dy - h); w <- mean(z$D / q); e <- mean(s) / w
  c(n = n, rmseY = sqrt(mean((z$dy - h)[z$D == 0]^2)), rmseD = rd, att = e, se = sqrt(mean(((s - z$D / q * e) / w)^2) / n), se_book = sqrt(mean((s / w)^2) / n)) }
A <- function(z, f, R = 20) round(rowMeans(suppressWarnings(sapply(1:R, function(i) dml(z, f)))), 4); f0 <- dy ~ 1; f1 <- dy ~ region + lemp.0 + lpop.0 + lavg_pay.0
cat("2004–2007 年（se 按正文公式，se_book 按官方代码）\n"); for (y in 2004:2007) { print(rbind(无控制变量 = A(mk(y), f0), 基础 = A(mk(y), f1))) }
cat("2002 年，官方代码的样本（处理县重复进入对照组）\n"); print(rbind(无控制变量 = A(mk(2002, TRUE), f0), 基础 = A(mk(2002, TRUE), f1))); cat("2002 年，不重复\n"); print(rbind(无控制变量 = A(mk(2002), f0), 基础 = A(mk(2002), f1)))
