"""第 14 章的补充图（在卷目录下运行：先 Rscript code/S14_gest.R，再 python3 code/supfig_S14.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

# ---- 图 1：网格搜索 ----
r = pd.read_csv('code/data/S14_grid.csv')
fig, axes = plt.subplots(2, 1, figsize=(5.4, 3.9), sharex=True, gridspec_kw={'hspace': 0.16})
ax = axes[0]; ax.fill_between(r.psi, r.a1 - 1.96 * r.se, r.a1 + 1.96 * r.se, color=sp.BLUE, alpha=0.18, lw=0); ax.plot(r.psi, r.a1, color=sp.BLUE)
ax.axhline(0, color=sp.INK, lw=0.8); ax.plot(3.446, 0, 'D', color=sp.VERMILLION, ms=6, zorder=4); ax.set_ylabel(r'$\hat\alpha_1$（95% 置信区间）')
ax.annotate(r'$\hat\psi_1=3.446$', (3.446, 0), (4.4, 0.055), color=sp.VERMILLION, fontsize=8.5, arrowprops=dict(arrowstyle='-', color=sp.VERMILLION, lw=0.7))
ax = axes[1]; ax.plot(r.psi, r.p, color=sp.BLUE); ax.axhline(0.05, color=sp.INK2, lw=0.8, ls='--'); ax.text(-1.9, 0.07, '$P=0.05$', fontsize=7.5, color=sp.INK2)
lo, hi = 2.55, 4.40; ax.axvspan(lo, hi, color=sp.VERMILLION, alpha=0.12, lw=0); ax.text((lo + hi) / 2, 1.03, '95% 置信区间', ha='center', fontsize=7.5, color=sp.VERMILLION)
ax.set_ylim(0, 1.15); ax.set_ylabel(r'检验 $\alpha_1=0$ 的 $P$ 值'); ax.set_xlabel(r'候选值 $\psi^\dagger$'); ax.set_xlim(-2, 9)
for a in axes:
    for v in (lo, hi): a.axvline(v, color=sp.VERMILLION, lw=0.8, ls=':')
sp.save(fig, 'figures/sup/S14-grid'); plt.close(fig)

# ---- 图 2：g 估计的直观含义（模拟：同一层 L 内，真实效应 3，可交换） ----
rng = np.random.default_rng(14); n = 400; y0 = rng.normal(2, 4, n); A = rng.binomial(1, 0.4, n); Y = y0 + 3 * A
fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.5), sharey=True, gridspec_kw={'wspace': 0.1})
for ax, p in zip(axes, [0, 3, 6]):
    H = Y - p * A
    for a, c in [(0, sp.BLUE), (1, sp.VERMILLION)]:
        v = H[A == a]; ax.scatter(a + rng.uniform(-.22, .22, len(v)), v, s=5, color=c, alpha=0.45, lw=0)
        ax.plot([a - .3, a + .3], [v.mean()] * 2, color=sp.INK, lw=1.8)
    ax.set_xticks([0, 1], ['未戒烟', '戒烟']); ax.set_xlim(-.5, 1.5); ax.grid(axis='x', visible=False)
    ax.set_title(rf'$\psi^\dagger={p}$：' + {0: '平移不足', 3: '两组相同', 6: '平移过度'}[p]); print(p, H[A == 1].mean() - H[A == 0].mean())
axes[0].set_ylabel(r'$H(\psi^\dagger)=Y-\psi^\dagger A$（kg）')
sp.save(fig, 'figures/sup/S14-shift'); plt.close(fig)

# ---- 图 3：对未测量混杂的敏感性分析（细节要点 14.2） ----
al = np.array([-.03, -.02, -.01, 0, .01, .02, .03]); es = np.array([5.00, 4.49, 3.97, 3.45, 2.91, 2.37, 1.82])
fig, ax = plt.subplots(figsize=(4.4, 2.5)); ax.plot(al, es, '-o', color=sp.BLUE, ms=4); ax.axvline(0, color=sp.INK2, lw=0.8, ls='--'); ax.plot(0, 3.45, 'D', color=sp.VERMILLION, ms=6, zorder=4)
ax.text(0.001, 4.75, '条件可交换性成立', fontsize=7.5, color=sp.INK2); ax.set_xlabel(r'假定的 $\alpha_1$（每 1 kg）'); ax.set_ylabel(r'$\hat\psi_1$（kg）'); ax.set_ylim(0, 5.5)
sp.save(fig, 'figures/sup/S14-sens'); plt.close(fig)
