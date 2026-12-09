"""配套 C08（Ding 第 21 章）的补充图（卷目录下运行：先 Rscript code/C08_iv.R，再 python3 code/supfig_C08.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import sci_palette as sp
sp.apply()
s = pd.read_csv('code/data/C08_sim.csv'); s.columns = ['ITT', 'AT', 'PP', 'IV']; x = np.linspace(0, 12, 500); fig, ax = plt.subplots(figsize=(5.8, 2.4))
for k, l, c in [('ITT', '意向性治疗分析', sp.BLUE), ('IV', '工具变量（Wald）', sp.GREEN), ('PP', '符合方案分析', sp.ORANGE), ('AT', '按实际处理分析', sp.VERMILLION)]:
    v = gaussian_kde(s[k])(x); ax.fill_between(x, v, color=c, alpha=0.35, lw=0); ax.plot(x, v, color=c, lw=1.2); ax.text(s[k].mean(), v.max() + 0.02, f'{l}\n均值 {s[k].mean():.1f}', ha='center', fontsize=7.5, color=sp.INK) if k != 'PP' else ax.text(7.0, v.max() + 0.02, f'{l}\n均值 {s[k].mean():.1f}', ha='center', fontsize=7.5)
ax.axvline(5, color=sp.INK, ls='--', lw=1); ax.set_yticks([]); ax.set_ylim(0, 0.78); ax.set_xlabel('效应的估计值（虚线：依从者中的真实效应）'); ax.set_xlim(0, 12)
sp.save(fig, 'figures/sup/C08-analyses'); plt.close(fig)
f = pd.read_csv('code/data/C08_far.csv'); fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.1), sharey=True)
for a, (t, l) in zip(ax, [('区间', '强：一个区间'), ('两段', '弱：两段'), ('全', '极弱：整条数轴')]):
    q = f[f.type == t]; a.plot(q.b, q.pv, color=sp.BLUE, lw=1.2); a.axhline(0.05, color=sp.VERMILLION, lw=0.9, ls='--'); a.fill_between(q.b, 0, 1, where=q.pv >= 0.05, color=sp.SKY, alpha=0.3, lw=0); a.set_title(f'{l}\n' + rf'$\hat\tau_D={q.tD.iloc[0]:.2f}$', fontsize=8.5); a.set_xlabel('$b$'); a.set_ylim(0, 1)
ax[0].set_xlim(-2, 6); ax[0].set_ylabel('$P$ 值'); fig.tight_layout(); sp.save(fig, 'figures/sup/C08-far'); plt.close(fig)
