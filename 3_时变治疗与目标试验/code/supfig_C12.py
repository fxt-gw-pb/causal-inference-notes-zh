"""C12 的补充图（在卷目录下运行：python3 code/supfig_C12.py；先运行 code/C12_interaction.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C12_interaction.csv').set_index('effect')
order = ['TE', 'NDE', 'NIE', 'CDE0', 'CDE1']
labels = ['总效应', '自然直接效应', '自然间接效应', '受控直接效应 $m=0$', '受控直接效应 $m=1$']
ys = list(range(len(order)))[::-1]
fig, ax = plt.subplots(figsize=(4.6, 2.5))
ax.scatter(d.loc[order, 'truth'], ys, s=40, facecolors='none', edgecolors=sp.INK, lw=1.1, label='真值', zorder=3)
ax.scatter(d.loc[order, 'bk'], [y + 0.14 for y in ys], s=16, marker='s', color=sp.VERMILLION,
           label='Baron–Kenny 法（无交互项）', zorder=4)
ax.scatter(d.loc[order, 'mf'], [y - 0.14 for y in ys], s=16, color=sp.BLUE,
           label='中介公式（含交互项）', zorder=4)
ax.set_yticks(ys); ax.set_yticklabels(labels)
ax.set_xlabel('效应（结局的均值差）'); ax.set_xlim(0.25, 1.45)
ax.grid(axis='x', lw=0.4, color=sp.GRID); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=7, loc='upper left')
fig.tight_layout()
sp.save(fig, 'figures/sup/C12-interaction')
