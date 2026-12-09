"""第 18 章的补充图（在卷目录下运行：先 Rscript code/S18_select.R，再 python3 code/supfig_S18.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import sci_palette as sp
sp.apply()
# ---- 图 1：该不该调整 ----
t = pd.read_csv('code/data/S18_scen.csv', index_col=0).loc[['f1', 'f2', 'f3', 'f4', 'f5', 'f6', 'f7']]
lab = ['图 18.1：对撞节点', '图 18.2：对撞节点的后代', '图 18.3：结局的后代', '图 18.4：中介变量', '图 18.5：治疗后测量的混杂因素', '图 18.6：治疗前的对撞节点', '图 18.7：工具变量']
fig, ax = plt.subplots(figsize=(5.8, 2.8)); y = np.arange(7, 0, -1); b0, b1 = t.unadj - t.true, t.adj - t.true
ax.hlines(y, b0, b1, color='#bbbbbb', lw=1.5, zorder=1); ax.plot(b0, y, 'o', color=sp.BLUE, ms=6.5, label='不调整'); ax.plot(b1, y, 's', color=sp.VERMILLION, ms=6, label='调整'); ax.axvline(0, color=sp.INK, lw=0.9); ax.set_yticks(y, lab); ax.set_xlabel('偏倚（估计值减去真实效应）'); ax.legend(loc='upper right', fontsize=8); ax.grid(axis='y', visible=False); ax.set_xlim(-0.45, 0.6)
sp.save(fig, 'figures/sup/S18-scen'); plt.close(fig)
# ---- 图 2：偏倚放大 ----
z = np.linspace(0, 0.8, 200); fig, ax = plt.subplots(figsize=(4.2, 2.4)); ax.plot(z ** 2, 0.3 + 0 * z, color=sp.BLUE, label='不调整 $Z$'); ax.plot(z ** 2, 0.3 / (1 - z ** 2), color=sp.VERMILLION, label='调整 $Z$'); ax.set_xlabel('$Z$ 能解释的 $A$ 的变异比例'); ax.set_ylabel('偏倚'); ax.set_ylim(0, 0.9); ax.legend(fontsize=8)
sp.save(fig, 'figures/sup/S18-zbias'); plt.close(fig)
# ---- 图 3：机器学习估计量 ----
d = pd.read_csv('code/data/S18_dml.csv'); tr = d.true[0]; fig, ax = plt.subplots(1, 4, figsize=(7.2, 2.1), sharex=True); x = np.linspace(-0.05, 0.8, 300)
for a, (k, l, c) in zip(ax, [('plug', '代入 g 公式', sp.ORANGE), ('full', '全样本 AIPW', sp.VERMILLION), ('split', '样本拆分 AIPW', sp.SKY), ('cross', '交叉拟合 AIPW', sp.BLUE)]):
    v = gaussian_kde(d[k])(x); a.fill_between(x, v, color=c, alpha=0.6, lw=0); a.axvline(tr, color=sp.INK, ls='--', lw=1); a.set_yticks([]); a.set_ylim(0, 6.2); a.set_title(l, fontsize=8.5); a.set_xticks([0, tr, 0.7], ['0', '真值', '0.7'])
    s = f'偏倚 {d[k].mean()-tr:+.2f}\n标准差 {d[k].std():.2f}'.replace('-0.00', '0.00'); 
    if k + '.se' in d: s += f'\n覆盖率 {100*(abs(d[k]-tr) < 1.96*d[k+".se"]).mean():.0f}%'
    a.text(0.97, 0.97, s, transform=a.transAxes, ha='right', va='top', fontsize=7.5); print(k, s)
fig.tight_layout(); sp.save(fig, 'figures/sup/S18-ml'); plt.close(fig)
