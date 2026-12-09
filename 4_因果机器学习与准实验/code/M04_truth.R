# M04：教程三种数据生成设定的真值（按协变量组合精确计算）；在卷目录下运行
g <- expand.grid(w1 = 0:1, w2 = 0:1, w3 = 0:4, w4 = 0:5)
p <- 0.5*ifelse(g$w2==1, .65, .35)*c(.125,.25,.25,.25,.125)[g$w3+1]*c(.1,.2,.2,.2,.2,.1)[g$w4+1]
f <- function(lab, e, lp) { a <- sum(p*plogis(lp+1)); b <- sum(p*plogis(lp))
  cat(sprintf("%-22s ATE %.4f MOR %.3f | e: 平均 %.3f 最小 %.4f 最大 %.3f | A=1 组平均 e %.3f，A=0 组 %.3f\n", lab, a-b, a*(1-b)/((1-a)*b),
      sum(p*e), min(e), max(e), sum(p*e*e)/sum(p*e), sum(p*(1-e)*e)/sum(p*(1-e)))) }
with(g, { lpA <- -1-.1*w1+.35*w2+.25*w3+.2*w4+.15*w2*w4
  f("Box 1（0.05*w2）", plogis(-5+.05*w2+.25*w3+.6*w4+.4*w2*w4), lpA)
  f("表 2 上（0.5*w2）",  plogis(-5+.5*w2+.25*w3+.6*w4+.4*w2*w4), lpA)
  f("表 2 下",           plogis(-5+.7*w1+.5*w2+.25*w3+.6*w4), -1-.1*w1+.35*w2+.25*w3+.15*w2*w4) })
