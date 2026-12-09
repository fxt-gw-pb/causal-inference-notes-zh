"""第 6 章的补充图（在卷目录下运行：python3 code/supfig_S06.py）。概率均为假想值，图中的风险由这些概率精确算出。"""
import sys; sys.path.insert(0, 'scripts')
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

def table(joint):
    """joint[(a, m, y)] -> 总体和按 m 分层的 Pr[Y=1|A=a]"""
    out = {}
    for s in ['all', 0, 1]:
        r = []
        for a in (0, 1):
            k = [(m, y) for m in (0, 1) for y in (0, 1) if s == 'all' or m == s]
            den = sum(joint[a, m, y] for m, y in k); r.append(sum(joint[a, m, y] for m, y in k if y) / den)
        out[s] = r
    return out
b = lambda p, v: p if v else 1 - p
R3 = [(a, m, y) for a in (0, 1) for m in (0, 1) for y in (0, 1)]
chain = {(a, m, y): .5 * b([.7, .3][a], m) * b([.05, .20][m], y) for a, m, y in R3}                  # 阿司匹林 -> 血小板聚集 -> 心脏病
fork = {(a, m, y): b(.3, m) * b([.1, .8][m], a) * b([.01, .10][m], y) for a, m, y in R3}             # 打火机 <- 吸烟 -> 肺癌
coll = {(a, m, y): b(.3, a) * b(.3, y) * b(.05 + .20 * a + .20 * y, m) for a, m, y in R3}            # 单倍型 -> 心脏病 <- 吸烟
P = [('链：$A \\rightarrow B \\rightarrow Y$', chain, ['全体', '$B=0$\n聚集低', '$B=1$\n聚集高'], '心脏病 $Y$ 的风险（%）', ('不服阿司匹林', '服阿司匹林')),
     ('分叉：$A \\leftarrow L \\rightarrow Y$', fork, ['全体', '$L=0$\n不吸烟', '$L=1$\n吸烟'], '肺癌 $Y$ 的风险（%）', ('不带打火机', '带打火机')),
     ('对撞：$A \\rightarrow L \\leftarrow Y$', coll, ['全体', '$L=0$\n无心脏病', '$L=1$\n有心脏病'], '吸烟者 $Y=1$ 的比例（%）', ('无该单倍型', '有该单倍型'))]
fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.65), gridspec_kw={'wspace': .38})
for ax, (t, j, xl, yl, lg) in zip(axes, P):
    T = table(j); print(t, {k: [round(100 * x, 1) for x in v] for k, v in T.items()})
    top = max(max(v) for v in T.values()) * 100
    for i, s in enumerate(['all', 0, 1]):
        r0, r1 = [100 * x for x in T[s]]; same = abs(r0 - r1) < 1e-9
        ax.plot([i - .13, i + .13], [r0, r1], color=sp.CONTEXT if same else sp.VERMILLION, lw=1.6, zorder=1)
        ax.scatter([i - .13], [r0], s=30, facecolor='white', edgecolor=sp.BLUE, lw=1.4, zorder=2, label=lg[0] if i == 0 else None)
        ax.scatter([i + .13], [r1], s=30, color=sp.BLUE, zorder=2, label=lg[1] if i == 0 else None)
        ax.text(i, max(r0, r1) + top * .065, '无关联' if same else '有关联', ha='center', fontsize=7, color=sp.INK2 if same else sp.VERMILLION)
    ax.axvline(.5, color=sp.LIGHT, lw=.8, ls='--')
    ax.set_xticks(range(3), xl); ax.set_xlim(-.5, 2.5); ax.set_ylim(0, top * 1.48); ax.set_ylabel(yl, labelpad=2); ax.set_title(t, fontsize=8.5); ax.grid(axis='x', visible=False)
    ax.legend(loc='upper left', fontsize=6.8, handletextpad=.1, borderaxespad=.1, labelspacing=.25)
sp.save(fig, 'figures/sup/S06-three')
