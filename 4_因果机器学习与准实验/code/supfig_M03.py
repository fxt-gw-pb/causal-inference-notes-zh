"""M03 补充图。在卷目录运行：python3 code/supfig_M03.py"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from pathlib import Path
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3   # FandolHei 是 CFF 字体，按 42 型嵌入时部分阅读器缺字
O = 'figures/sup/M03-'

# 1 收敛速度
fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.9)); n = np.logspace(2, 5, 100)
a.plot(n, (n / 100) ** .2, color=sp.VERMILLION); a.plot(n, (n / 100) ** -.1, color=sp.BLUE)
a.text(1.6e4, 3.05, '回归、IPW', color=sp.VERMILLION, ha='right'); a.text(9e4, .68, 'AIPW', color=sp.BLUE, ha='right')
a.set_xscale('log'); a.set_ylim(0, 4.2); a.set_xlabel('样本量 $n$'); a.set_ylabel(r'$\sqrt{n}\times$ 偏倚（相对值）')
m = np.linspace(0, .25, 200); c = .5 - m / (1 - 2 * m); h = c / (1 + 2 * c); g = np.linspace(0, .5, 200)
lo = np.where(g <= .25, np.interp(g, m, h), 0)
b.fill_between(g, lo, .5 - g, where=.5 - g >= lo, color=sp.BLUE, alpha=.15, lw=0); b.fill_between(g, .5 - g, .5, color=sp.BLUE, alpha=.42, lw=0)
for d in (1, 4, 8): r = 2 / (4 + d); b.plot(r, r, 'o', color=sp.INK, ms=4.5, clip_on=False); b.annotate(f'$d={d}$', (r, r), (5, 4), textcoords='offset points')
b.set_xlim(0, .5); b.set_ylim(0, .5); b.set_aspect('equal'); b.grid(False); b.set_xlabel(r'$\alpha_\mu$（结局模型）'); b.set_ylabel(r'$\alpha_e$（倾向评分）')
fig.tight_layout(w_pad=2.5); sp.save(fig, O + 'rates')

# 2 三项分解
if Path('code/data/M03_terms.csv').exists():
    t = pd.read_csv('code/data/M03_terms.csv'); fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.8), sharey=True)
    for ax, cf, tt in [(axs[0], True, '交叉拟合'), (axs[1], False, '同一批数据拟合并代入')]:
        s = t[t.cf == cf]
        for k, col, l, mk in [('t1', sp.BLUE, '第一项：结局模型误差', 'o'), ('t2', sp.ORANGE, '第二项：倾向评分误差', 's'), ('t3', sp.GREEN, '第三项：两个误差的乘积', '^'), ('total', sp.INK, '合计', 'D')]:
            ax.plot(s.n, s[k], color=col, marker=mk, ms=4, label=l, ls='--' if k == 'total' else '-')
        ax.plot(s.n, s.mean_total.abs(), color=sp.CONTEXT, marker='x', ms=4, ls=':', label='合计的平均偏倚')
        ax.set_xscale('log'); ax.set_xticks([500, 1000, 2000, 4000, 8000]); ax.set_xticklabels(['500', '1000', '2000', '4000', '8000']); ax.minorticks_off()
        ax.set_title(tt); ax.set_xlabel('样本量 $n$')
    axs[0].set_ylabel(r'$\sqrt{n}\times$ 误差的均方根'); axs[0].set_ylim(0); axs[1].legend(fontsize=7.2, loc='upper right')
    fig.tight_layout(); sp.save(fig, O + 'terms')

# 3 已知倾向评分
if Path('code/data/M03_known.csv').exists():
    k = pd.read_csv('code/data/M03_known.csv').set_index('est'); fig, ax = plt.subplots(figsize=(5.4, 2.5))
    nm = [('ipw_true', 'IPW，真实倾向评分', sp.VERMILLION), ('ipw_logit', 'IPW，logistic 回归估计', sp.ORANGE), ('aipw_true_knn', 'AIPW，真实倾向评分 + k 近邻', sp.BLUE), ('aipw_true_rf', 'AIPW，真实倾向评分 + 随机森林', sp.BLUE), ('aipw_rf_rf', 'AIPW，两者都用随机森林', sp.SKY)]
    for i, (q, l, c) in enumerate(nm):
        v = k.loc[q, 'rootn_sd']; ax.plot(v, -i, 'o', color=c, ms=6); ax.text(v + .18, -i, f'{v:.2f}', va='center')
    ax.axvline(k.eff.iloc[0], color=sp.INK, lw=.9, ls='--'); ax.text(k.eff.iloc[0] + .1, .62, r'下界 $\sqrt{V^*}$', va='center')
    ax.set_yticks([-i for i in range(5)]); ax.set_yticklabels([x[1] for x in nm]); ax.set_ylim(-4.5, 1); ax.set_xlim(0, 9); ax.grid(axis='y', visible=False)
    ax.set_xlabel(r'$\sqrt{n}\times$ 估计值的标准差'); sp.save(fig, O + 'known')
