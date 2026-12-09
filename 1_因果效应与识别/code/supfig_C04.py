"""C04 的补充图（在卷目录下运行：python3 code/supfig_C04.py；先运行 code/C04_butterfly.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C04_butterfly.csv')
fig, ax = plt.subplots(figsize=(4.8, 2.9))
for s, ls in [(1.0, '-'), (0.5, '--')]:
    t = d[d.s == s]
    ax.plot(t.k, t.unadj.abs(), color=sp.VERMILLION, ls=ls, lw=1.5, label=f'不调整 $X$（$s = {s:g}$）')
    ax.plot(t.k, t.adj.abs(), color=sp.BLUE, ls=ls, lw=1.5, label=f'调整 $X$（$s = {s:g}$）')
ax.annotate('$k = 0$：纯 M 结构，\n只有调整才有偏倚', xy=(0.0, 0.2), xytext=(0.07, 0.30), fontsize=6.8,
            color=sp.INK2, arrowprops=dict(arrowstyle='->', color=sp.INK2, lw=0.6))
ax.set_xlabel('$X$ 对 $Z$、$Y$ 的直接作用 $k$')
ax.set_ylabel('偏倚的绝对值（真实效应为 0）')
ax.set_xlim(0, 0.6); ax.set_ylim(0, 0.45)
ax.grid(lw=0.4, color=sp.GRID); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=6.8, loc='lower right', bbox_to_anchor=(1.0, 0.12), ncol=2)
fig.tight_layout()
sp.save(fig, 'figures/sup/C04-butterfly')
