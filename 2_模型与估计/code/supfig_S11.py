"""第 11 章的补充图（在卷目录下运行：先 Rscript code/S11_models.R，再 python3 code/supfig_S11.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from numpy.polynomial import Polynomial
from scipy.stats import gaussian_kde
import sci_palette as sp
sp.apply()

w = pd.read_csv('code/data/S11_weights.csv')
A, Y = w.A3.values, w.Y3.values

# ---- 图 1：参数越多，曲线越不平滑 ----
fig, axes = plt.subplots(1, 4, figsize=(7.0, 2.2), sharey=True, gridspec_kw={'wspace': 0.2})
g = np.linspace(0, 100, 2001)
for ax, deg in zip(axes, [1, 2, 5, 15]):
    p = Polynomial.fit(A, Y, deg)
    ax.plot(g, p(g), color=sp.BLUE, lw=1.4)
    ax.plot(A, Y, 'o', ms=3.2, color=sp.INK)
    e = p(90)
    ax.axvline(90, color=sp.LIGHT, lw=0.8, ls='--')
    if 0 < e < 290: ax.plot(90, e, 'D', ms=5.5, color=sp.VERMILLION, zorder=4)
    ax.set_title(f'{deg + 1} 个参数' + ('（插值）' if deg == 15 else ''))
    ax.text(0.04, 0.96, r'$\hat{\mathrm{E}}[Y|A=90]$' + f'\n$={e:.1f}$' if abs(e) < 1e4 else '', transform=ax.transAxes, va='top', fontsize=7.5, color=sp.VERMILLION)
    ax.set_ylim(-20, 290); ax.set_xlim(0, 100); ax.set_xlabel('剂量 $A$'); print(deg, e, np.abs(p(A)-Y).max())
axes[0].set_ylabel('$Y$')
sp.save(fig, 'figures/sup/S11-smooth'); plt.close(fig)

# ---- 图 2：估计 E[Y|A=90] 时各人的权重 ----
fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.2), sharey=True, gridspec_kw={'wspace': 0.1})
for ax, (k, t) in zip(axes, [('W2', '2 参数线性模型'), ('W3', '3 参数线性模型'), ('Wk', '核回归（带宽 $h=10$）')]):
    v = w[k].values
    ax.vlines(A, 0, v, color=np.where(v >= 0, sp.BLUE, sp.VERMILLION), lw=2)
    ax.plot(A, v, 'o', ms=3, color=sp.INK); ax.axhline(0, color=sp.INK2, lw=0.6)
    ax.axvline(90, color=sp.CONTEXT, lw=0.8, ls='--'); ax.set_title(t); ax.set_xlabel('剂量 $A$'); ax.set_xlim(-2, 102)
    print(k, round(v.sum(), 3), round((v * Y).sum(), 1))
axes[0].set_ylabel('权重'); axes[0].text(89, axes[0].get_ylim()[1] * 0.95, '$A=90$', ha='right', va='top', fontsize=7.5, color=sp.INK2)
sp.save(fig, 'figures/sup/S11-borrow'); plt.close(fig)

# ---- 图 3：偏倚与方差 ----
s = pd.read_csv('code/data/S11_sim.csv')
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.4), sharey=True, gridspec_kw={'wspace': 0.08})
x = np.linspace(110, 310, 400)
for ax, (k, tr, t) in zip(axes, [('curve', 199.6, '真实关系为曲线'), ('line', 217.1, '真实关系为直线')]):
    for j, c, l in [(2, sp.BLUE, '2 参数模型'), (3, sp.ORANGE, '3 参数模型')]:
        d = gaussian_kde(s[f'{k}{j}'])(x)
        ax.plot(x, d, color=c, label=l); ax.fill_between(x, d, color=c, alpha=0.12, lw=0)
    ax.axvline(tr, color=sp.INK, lw=1, ls='--'); ax.set_title(t); ax.set_xlabel(r'$\hat{\mathrm{E}}[Y|A=90]$')
    ax.text(tr - 2, 0.0236, f'真值 {tr}', ha='right', va='top', fontsize=7.5); ax.set_ylim(0, 0.0245); ax.set_yticks([])
axes[0].set_ylabel('抽样分布'); axes[1].legend(loc='upper right', fontsize=7)
sp.save(fig, 'figures/sup/S11-biasvar'); plt.close(fig)
