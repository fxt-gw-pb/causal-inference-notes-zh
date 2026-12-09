"""C10 的补充图（在卷目录下运行：python3 code/supfig_C10.py；先运行 code/C10_estimands.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C10_estimands.csv').set_index('strategy')
cont = ['疗法策略', '假想策略', '在治策略', '主层策略']
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.6, 2.4), gridspec_kw={'width_ratios': [2.3, 1]})
ys = list(range(len(cont)))[::-1]
ax1.scatter(d.loc[cont, 'truth'], ys, s=34, facecolors='none', edgecolors=sp.INK, lw=1.1, label='真值', zorder=3)
ax1.scatter(d.loc[cont, 'estimate'], ys, s=16, color=sp.BLUE, label='估计', zorder=4)
ax1.set_yticks(ys); ax1.set_yticklabels(cont)
ax1.set_xlabel('HbA1c 均值差（新药减安慰剂，个百分点）'); ax1.set_xlim(-1.08, -0.78)
ax1.grid(axis='x', lw=0.4, color=sp.GRID); ax1.set_axisbelow(True)
ax1.annotate('只比较未用挽救药者', xy=(d.loc['主层策略', 'estimate'], 0), xytext=(-0.9, 0.55),
             fontsize=6.8, color=sp.VERMILLION, arrowprops=dict(arrowstyle='->', lw=0.7, color=sp.VERMILLION))
ax1.legend(frameon=False, fontsize=7, loc='upper left')
ax1.set_title('连续结局', fontsize=8.5)
ax2.scatter([d.loc['复合变量策略', 'truth']], [0], s=34, facecolors='none', edgecolors=sp.INK, lw=1.1, zorder=3)
ax2.scatter([d.loc['复合变量策略', 'estimate']], [0], s=16, color=sp.BLUE, zorder=4)
ax2.set_yticks([0]); ax2.set_yticklabels(['复合变量策略']); ax2.set_ylim(-1, 1)
ax2.set_xlim(0.3, 0.42); ax2.set_xlabel('达标且未用挽救药的比例之差')
ax2.grid(axis='x', lw=0.4, color=sp.GRID); ax2.set_axisbelow(True)
ax2.set_title('二分类复合结局', fontsize=8.5)
fig.tight_layout()
sp.save(fig, 'figures/sup/C10-estimands')
