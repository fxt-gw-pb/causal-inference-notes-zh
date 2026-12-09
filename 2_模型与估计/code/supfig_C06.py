"""配套 C06（Ding 第 12 章）的补充图（卷目录下运行：先 Rscript code/C06_dr.R，再 python3 code/supfig_C06.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
fig, ax = plt.subplots(1, 4, figsize=(7.2, 2.2), sharey=True); T = ['两个模型都对', '倾向评分模型错', '结局模型错', '两个模型都错']; N = ['结局回归', 'HT', 'Hajek', '双重稳健']; C = [sp.ORANGE, sp.SKY, sp.BLUE, sp.VERMILLION]
for k, a in enumerate(ax):
    d = pd.read_csv(f'code/data/C06_case{k+1}.csv'); y = np.arange(4, 0, -1)
    for i, c in enumerate(d.columns):
        lo, hi = np.percentile(d[c], [2.5, 97.5]); a.plot([lo, hi], [y[i]] * 2, color=C[i], lw=2.2); a.plot(d[c].mean(), y[i], 'o', color=C[i], ms=6)
    a.axvline(0, color=sp.INK, lw=0.9, ls='--'); a.set_title(f'情形 {k+1}：{T[k]}', fontsize=8.3); a.set_xlim(-2.7, 1.1); a.set_ylim(0.5, 4.5); a.grid(axis='y', visible=False); a.set_xlabel('估计值减去真值', fontsize=8)
ax[0].set_yticks(y, N); fig.tight_layout(); sp.save(fig, 'figures/sup/C06-sim'); plt.close(fig)
