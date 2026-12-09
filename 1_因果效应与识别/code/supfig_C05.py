"""C05 的补充图（在卷目录下运行：python3 code/supfig_C05.py；先运行 code/C05_sa_nhanes.R）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C05_table18_2.csv')
lab = ['1/2', '1/1.7', '1/1.5', '1/1.3', '1', '1.3', '1.5', '1.7', '2']
E = sorted(d.e1.unique())
fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.1), sharey=True)
norm = TwoSlopeNorm(vmin=-21, vcenter=0, vmax=15)
for ax, col, title in [(axes[0], 'book', '原书表 18.2（代码中增广项符号相反）'),
                       (axes[1], 'dr_fixed', '按 Ding 18.3.1 节公式改正符号后')]:
    M = np.array([[d[(d.e1 == a) & (d.e0 == b)][col].iloc[0] for b in E] for a in E])
    im = ax.imshow(M, cmap=sp.DIVERGING, norm=norm, origin='upper'); ax.grid(False)
    for i in range(9):
        for j in range(9):
            v = round(M[i, j], 1) + 0.0
            ax.text(j, i, f'{v:.1f}', ha='center', va='center', fontsize=5.2,
                    color='white' if abs(v) > 11 else sp.INK)
    ax.add_patch(plt.Rectangle((3.5, 3.5), 1, 1, fill=False, ec=sp.INK, lw=1.1))
    ax.set_xticks(range(9)); ax.set_xticklabels(lab, fontsize=6, rotation=45)
    ax.set_yticks(range(9)); ax.set_yticklabels(lab, fontsize=6)
    ax.set_xlabel(r'$\varepsilon_0$'); ax.set_title(title, fontsize=7.5)
axes[0].set_ylabel(r'$\varepsilon_1$')
cb = fig.colorbar(im, ax=axes, shrink=0.85, pad=0.02); cb.set_label('平均因果效应估计（BMI）', fontsize=7)
cb.ax.tick_params(labelsize=6)
sp.save(fig, 'figures/sup/C05-table18-2')
