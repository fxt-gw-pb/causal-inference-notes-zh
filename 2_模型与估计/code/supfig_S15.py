"""第 15 章的补充图（在卷目录下运行：先 Rscript code/S15_ps.R，再 python3 code/supfig_S15.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import sci_palette as sp
sp.apply()
# ---- 图 1：十分位数分层 ----
t = pd.read_csv('code/data/S15_decile.csv'); y = np.arange(10, 0, -1)
fig, ax = plt.subplots(figsize=(5.4, 3.3)); ax.hlines(y, t.lo, t.hi, color=sp.BLUE, lw=1.4); ax.plot(t.e, y, 's', color=sp.BLUE, ms=5)
ax.hlines(0, 2.6, 4.4, color=sp.VERMILLION, lw=1.8); ax.plot(3.5, 0, 'D', color=sp.VERMILLION, ms=7); ax.axvline(0, color=sp.INK, lw=0.8); ax.axvline(3.5, color=sp.VERMILLION, lw=0.7, ls=':')
ax.set_yticks(list(y) + [0], [f'第 {k} 层（戒烟 {a} / 未戒烟 {b}）' for k, a, b in zip(t.k, t.n1, t.n0)] + ['合并（不含乘积项）']); ax.set_xlabel('戒烟组与未戒烟组体重变化之差（kg）'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/S15-decile'); plt.close(fig)
# ---- 图 2：匹配 ----
d = pd.read_csv('code/data/S15_ps.csv'); b = np.arange(0.04, 0.82, 0.02); c = (b[:-1] + b[1:]) / 2
fig, ax = plt.subplots(figsize=(5.6, 2.9))
for g, s, cl, l in [(1, 1, sp.VERMILLION, '戒烟者'), (0, -1, sp.BLUE, '未戒烟者')]:
    q = d[d.qsmk == g]; h, _ = np.histogram(q.ps, b); m, _ = np.histogram(q.ps[q.matched], b)
    ax.bar(c, s * h, 0.0185, color=cl, alpha=0.25, label=f'{l}，未匹配（{(~q.matched).sum()} 人）'); ax.bar(c, s * m, 0.0185, color=cl, label=f'{l}，已匹配（{q.matched.sum()} 人）')
ax.axhline(0, color=sp.INK, lw=0.6); ax.set_yticks([-100, -75, -50, -25, 0, 25], ['100', '75', '50', '25', '0', '25']); ax.set_ylabel('人数'); ax.set_xlabel(r'估计的倾向评分 $\hat\pi(L)$'); ax.legend(fontsize=7, loc='lower right'); ax.set_xlim(0.03, 0.82)
sp.save(fig, 'figures/sup/S15-match'); plt.close(fig)
# ---- 图 3：医院的例子 ----
s = pd.read_csv('code/data/S15_hosp.csv'); x = np.linspace(0, 2, 400)
fig, ax = plt.subplots(figsize=(4.6, 2.3))
for k, cl, l in [('noH', sp.BLUE, '模型不含医院'), ('H', sp.VERMILLION, '模型含医院')]:
    v = gaussian_kde(s[k])(x); ax.plot(x, v, color=cl, label=f'{l}（标准差 {s[k].std():.2f}）'); ax.fill_between(x, v, color=cl, alpha=0.12, lw=0)
ax.axvline(1, color=sp.INK, lw=1, ls='--'); ax.set_xlabel('IP 加权估计值（真值为 1）'); ax.set_yticks([]); ax.set_ylabel('抽样分布'); ax.legend(fontsize=7, loc='upper right'); ax.set_xlim(0.1, 2)
sp.save(fig, 'figures/sup/S15-hosp'); plt.close(fig)
