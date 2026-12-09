"""C03 的补充图（在卷目录下运行：python3 code/supfig_C03.py；先运行 code/C03_freedman_lin.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C03_freedman_lin.csv')
style = {'Neyman': (sp.INK2, '-', 'o', '不调整（均值差）'),
         'Fisher': (sp.VERMILLION, '--', 's', 'Fisher 的 ANCOVA'),
         'Lin': (sp.BLUE, '-', '^', 'Lin（2013）交互回归')}
fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.7), sharey=True)
titles = {'A': 'A：两组斜率相同', 'B': 'B：两组斜率不同'}
for ax, sc in zip(axes, ['A', 'B']):
    for m, (c, ls, mk, lab) in style.items():
        s = d[(d.scenario == sc) & (d.method == m)]
        ax.plot(s.p, s.sd, color=c, ls=ls, lw=1.4, marker=mk, ms=3.2, label=lab)
    ax.set_title(titles[sc], fontsize=8.5)
    ax.set_xlabel('处理组比例 $n_1 / n$')
    ax.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9])
    ax.set_ylim(0, 0.42)
    ax.grid(lw=0.4, color=sp.GRID); ax.set_axisbelow(True)
axes[0].set_ylabel('估计量的真实标准差')
axes[1].legend(frameon=False, fontsize=7, loc='upper center')
fig.tight_layout()
sp.save(fig, 'figures/sup/C03-freedman-lin')
