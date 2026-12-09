# 第 6 章：用 dagitty 检查 d-分离
library(dagitty)
g64 <- dagitty("dag { A -> L <- Y }")                        # 图 6.4、6.7
g68 <- dagitty("dag { A -> L <- Y ; L -> C }")               # 图 6.8
g61 <- dagitty("dag { L -> A -> Y ; L -> Y }")               # 图 6.1
g65 <- dagitty("dag { A -> B -> Y }")                        # 图 6.5
g63 <- dagitty("dag { A <- L -> Y }")                        # 图 6.3、6.6
dseparated(g64, "A", "Y"); dseparated(g64, "A", "Y", "L")    # TRUE, FALSE
dseparated(g68, "A", "Y"); dseparated(g68, "A", "Y", "C")    # TRUE, FALSE
dseparated(g65, "A", "Y"); dseparated(g65, "A", "Y", "B")    # FALSE, TRUE
dseparated(g63, "A", "Y"); dseparated(g63, "A", "Y", "L")    # FALSE, TRUE
paths(g61, "A", "L")                                         # L -> A 开放；A -> Y <- L 阻断
paths(g68, "A", "Y", "C")
impliedConditionalIndependencies(g68)
g69 <- dagitty("dag { L -> A -> Y ; L -> Y ; L -> S ; A -> S }")     # 图 6.9：匹配
paths(g69, "A", "L", "S")
