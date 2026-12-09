"""第 13 章的补充图（在卷目录下运行：先 Rscript code/S13_gformula.R，再 python3 code/supfig_S13.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

# ---- 图 1：对每个人预测两次 ----
a = pd.read_csv('code/data/S13_all.csv')
rng = np.random.default_rng(3); idx = rng.choice(len(a), 40, replace=False)
fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.8), gridspec_kw={'wspace': 0.28, 'width_ratios': [1, 1.25]})
ax = axes[0]
for i in idx: ax.plot([0, 1], [a.p0[i], a.p1[i]], color=sp.LIGHT, lw=0.8, zorder=1)
ax.plot([0] * 40, a.p0[idx], 'o', ms=3, color=sp.BLUE); ax.plot([1] * 40, a.p1[idx], 'o', ms=3, color=sp.VERMILLION)
ax.plot([0, 1], [a.p0.mean(), a.p1.mean()], '-D', color=sp.INK, ms=6, lw=2, zorder=5)
ax.set_xticks([0, 1], ['设 $A=0$', '设 $A=1$']); ax.set_xlim(-0.35, 1.35); ax.set_ylabel('预测的体重变化（kg）'); ax.grid(axis='x', visible=False); ax.set_title('随机抽取的 40 人')
ax = axes[1]; b = np.arange(-12, 14, 0.5)
ax.hist(a.p0, b, color=sp.BLUE, alpha=0.6, label='设所有人 $A=0$'); ax.hist(a.p1, b, color=sp.VERMILLION, alpha=0.6, label='设所有人 $A=1$')
for v, c, h in [(a.p0.mean(), sp.BLUE, 'right'), (a.p1.mean(), sp.VERMILLION, 'left')]:
    ax.axvline(v, color=c, lw=1.2, ls='--'); ax.text(v + (0.2 if h == 'left' else -0.2), 172, f'均值 {v:.2f}', color=c, ha=h, fontsize=8)
ax.set_ylim(0, 188); ax.set_xlim(-9, 12.5); ax.set_xlabel('预测的体重变化（kg）'); ax.set_ylabel('人数'); ax.legend(loc='upper left', fontsize=7, bbox_to_anchor=(0, 0.9)); ax.set_title('全部 1629 人')
sp.save(fig, 'figures/sup/S13-predict'); plt.close(fig)

# ---- 图 2：自助法 ----
d = pd.read_csv('code/data/S13_boot.csv')['diff'].values; e, se = 3.519, d.std(ddof=1)
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.4), gridspec_kw={'wspace': 0.28, 'width_ratios': [1.4, 1]})
ax = axes[0]; ax.hist(d, 40, color=sp.SKY); ax.axvline(e, color=sp.INK, lw=1.2)
for s in (-1, 1): ax.axvline(e + s * 1.96 * se, color=sp.VERMILLION, lw=1.1, ls='--')
t = ax.get_ylim()[1]; ax.text(e, t * 1.02, '3.52', ha='center', fontsize=8); ax.text(e - 1.96 * se, t * 1.02, f'{e-1.96*se:.2f}', ha='center', fontsize=8, color=sp.VERMILLION); ax.text(e + 1.96 * se, t * 1.02, f'{e+1.96*se:.2f}', ha='center', fontsize=8, color=sp.VERMILLION)
ax.set_xlabel('自助样本中的效应估计值（kg）'); ax.set_ylabel('样本数')
ax = axes[1]; k = np.arange(10, 1001); s = np.array([d[:i].std(ddof=1) for i in k]); ax.plot(k, s, color=sp.BLUE); ax.axhline(se, color=sp.CONTEXT, lw=0.8, ls='--'); ax.set_xlabel('自助样本的个数'); ax.set_ylabel('标准误的估计值'); ax.set_ylim(0.3, 0.7)
sp.save(fig, 'figures/sup/S13-boot'); plt.close(fig)
