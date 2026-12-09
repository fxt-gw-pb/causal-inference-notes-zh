"""第 10 章的补充图（在卷目录下运行：先 Rscript code/S10_random.R，再 python3 code/supfig_S10.py）。"""
import sys, csv; sys.path.insert(0, 'scripts')
from math import comb
import numpy as np, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
rng = np.random.default_rng(3)
# (1) 置信区间的覆盖：左，40 个样本（n=100, p=.3）；右，Wald 区间的精确覆盖率
fig, (a, c) = plt.subplots(1, 2, figsize=(6.6, 2.7), gridspec_kw={'wspace': .3, 'width_ratios': [1, 1.15]})
n, p = 100, .3; ph = rng.binomial(n, p, 40) / n; h = 1.96 * np.sqrt(ph * (1 - ph) / n); miss = (ph - h > p) | (ph + h < p)
for i in range(40): a.plot([i, i], [ph[i] - h[i], ph[i] + h[i]], color=sp.VERMILLION if miss[i] else sp.BLUE, lw=1.3); a.plot(i, ph[i], 'o', ms=2.4, color=sp.VERMILLION if miss[i] else sp.BLUE)
a.axhline(p, color=sp.INK2, lw=.9); a.set_xlabel('研究（$n=100$）'); a.set_ylabel('风险及 95% 置信区间'); a.set_title(f'40 项研究，{miss.sum()} 项未覆盖真值 0.3', fontsize=8.5); a.set_xticks([]); a.grid(axis='x', visible=False)
def cover(n, p):
    k = np.arange(n + 1); q = k / n; h = 1.96 * np.sqrt(q * (1 - q) / n); pm = np.array([comb(n, int(j)) * p ** int(j) * (1 - p) ** (n - int(j)) for j in k])
    return 100 * pm[(q - h <= p) & (p <= q + h)].sum()
g = np.linspace(.03, .97, 471)
for m, col, lw in ((13, sp.VERMILLION, 1.2), (200, sp.BLUE, 1.1)): c.plot(g, [cover(m, t) for t in g], color=col, lw=lw, label=f'$n={m}$')
c.axhline(95, color=sp.INK2, lw=.9, ls='--'); c.set_ylim(30, 101); c.set_xlabel('真实风险 $p$'); c.set_ylabel('Wald 区间的覆盖率（%）'); c.set_title('小样本时覆盖不足', fontsize=8.5); c.legend(fontsize=7.5, loc='lower center')
print('未覆盖', miss.sum(), ' 覆盖率 n=13:', [(t, round(cover(13, t), 1)) for t in (.1, .3, .5)], ' n=200:', [(t, round(cover(200, t), 1)) for t in (.1, .3, .5)])
sp.save(fig, 'figures/sup/S10-ci')

# (2) 随机误差与系统偏倚：真实风险差 0，混杂造成 .05 的偏倚
fig, ax = plt.subplots(figsize=(5.0, 2.5)); ax.axhline(0, color=sp.INK2, lw=.9)
for i, m in enumerate([200, 1000, 5000, 25000]):
    h = 1.96 * np.sqrt(2 * .2 * .8 / (m / 2))
    for dx, e, col, mk, lab in ((-.1, 0, sp.BLUE, 'o', '没有系统偏倚'), (.1, .05, sp.VERMILLION, 's', '有混杂（偏倚 5 个百分点）')):
        ax.errorbar(i + dx, 100 * e, yerr=100 * h, fmt=mk, ms=4.5, color=col, capsize=2.5, lw=1.4, label=lab if i == 0 else None)
    print(m, round(100 * h, 1))
ax.set_xticks(range(4), ['200', '1000', '5000', '25000']); ax.set_xlabel('研究人数'); ax.set_ylabel('风险差（百分点）'); ax.grid(axis='x', visible=False); ax.legend(fontsize=7.5, loc='upper right'); ax.set_ylim(-13, 19)
sp.save(fig, 'figures/sup/S10-bias')

# (3) 条件性
S = np.array([[float(v) for v in r] for r in list(csv.reader(open('code/S10_sim.csv')))[1:]]); d, un, ad = S.T
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.6), sharey=True, gridspec_kw={'wspace': .08})
for x, y, t, col in ((ax[0], un, '未调整', sp.VERMILLION), (ax[1], ad, '按 $L$ 调整', sp.BLUE)):
    x.scatter(100 * d, 100 * y, s=4, color=col, alpha=.35, lw=0); x.axhline(0, color=sp.INK2, lw=.9); b1, b0 = np.polyfit(d, y, 1); z = np.array([-.2, .2]); x.plot(100 * z, 100 * (b0 + b1 * z), color=sp.INK2, lw=1.4, ls='--')
    x.set_title(t, fontsize=8.5); x.set_xlabel('治疗组与对照组吸烟率之差（百分点）'); x.set_xlim(-22, 22); x.set_ylim(-21, 21); print(t, '斜率', round(b1, 2))
ax[0].set_ylabel('风险差估计值（百分点）')
sp.save(fig, 'figures/sup/S10-cond')

# (4) 维数灾难
R = np.array([[float(v) for v in r] for r in list(csv.reader(open('code/S10_curse.csv')))[1:]])
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.4), gridspec_kw={'wspace': .3})
ax[0].plot(R[:, 0], R[:, 1], color=sp.BLUE, marker='o', ms=3.5, lw=1.6); ax[0].set_ylabel('可用于比较的人（%）'); ax[0].set_ylim(0, 105)
ax[1].plot(R[:, 0], R[:, 2], color=sp.VERMILLION, marker='o', ms=3.5, lw=1.6); ax[1].axhline(R[0, 2], color=sp.INK2, lw=.9, ls='--'); ax[1].text(0, R[0, 2] + .05, '未调整', fontsize=7.5, color=sp.INK2); ax[1].set_ylabel('95% 置信区间的宽度'); ax[1].set_ylim(0, 1.6)
for x in ax: x.set_xlabel('二分类协变量的个数'); x.set_xticks(range(0, 13, 2))
sp.save(fig, 'figures/sup/S10-curse')
