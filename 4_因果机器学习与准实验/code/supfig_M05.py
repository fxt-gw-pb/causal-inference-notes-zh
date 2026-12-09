"""M05 补充图。在卷目录运行：python3 code/supfig_M05.py"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from pathlib import Path
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3   # FandolHei 是 CFF 字体，按 42 型嵌入时部分阅读器缺字
O, D = 'figures/sup/M05-', 'code/data/M05_'

# 1 森林权重
w = pd.read_csv(D + 'weights.csv'); fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.8), sharey=True)
for ax, k, x0 in [(axs[0], 'w1', 3), (axs[1], 'w2', 7)]:
    ax.scatter(w.inc / 1e4, w.age, s=1.2, color=sp.CONTEXT, alpha=.35, lw=0, rasterized=True); m = w[w[k] > 0].sort_values(k)
    ax.scatter(m.inc / 1e4, m.age, s=2200 * m[k], color=sp.BLUE, alpha=.45, lw=0, rasterized=True); ax.plot(x0, w.age.median(), '+', color=sp.VERMILLION, ms=10, mew=2)
    ax.set_xlim(0, 12); ax.set_title(f'目标家庭：收入 {x0} 万美元'); ax.set_xlabel('收入（万美元）')
axs[0].set_ylabel('年龄（岁）'); fig.tight_layout(w_pad=1.5); sp.save(fig, O + 'weights')

# 2 401(k)：GATE 与收入曲线（单位：万美元）
bk = np.array([.438, .331, .564, .804, 1.430]), np.array([.029, .057, .060, .096, .197])     # 按官方笔记本重现的图 14.1（src/ext/M05/gate_nb.R，种子 1）
G = pd.read_csv(D + 'gate.csv'); fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 3)); x = np.arange(5)
a.errorbar(x - .15, bk[0], yerr=1.96 * bk[1], fmt='s', color=sp.VERMILLION, ms=4, label='图 28.1：全样本拟合')
a.vlines(x + .15, G.slo / 1e4, G.shi / 1e4, color=sp.BLUE, lw=.9); a.errorbar(x + .15, G.est / 1e4, yerr=1.96 * G.se / 1e4, fmt='o', color=sp.BLUE, ms=4.5, lw=2.4, label='交叉拟合')
a.axhline(0, color=sp.INK2, lw=.7); a.set_xticks(x); a.set_xticklabels(['最低', '2', '3', '4', '最高']); a.set_xlabel('收入五分组'); a.set_ylabel('资格的平均效应（万美元）'); a.legend(loc='upper left'); a.grid(axis='x', visible=False)
p, q, r = (pd.read_csv(D + f) for f in ('book_poly_printed.csv', 'book_poly_fixed.csv', 'poly1.csv'))
for t, c, ls, l in [(p, sp.VERMILLION, '-', '图 28.2 所画的曲线'), (q, sp.ORANGE, '--', '同一系数，改用正确的基')]:
    t = t[(t.inc > 1e4) & (t.inc < 1e5)]; b.plot(t.inc / 1e4, t.est, color=c, ls=ls, label=l)
b.fill_between(r.inc / 1e4, r.slo / 1e4, r.shi / 1e4, color=sp.BLUE, alpha=.15, lw=0); b.fill_between(r.inc / 1e4, r.lo / 1e4, r.hi / 1e4, color=sp.BLUE, alpha=.22, lw=0); b.plot(r.inc / 1e4, r.est / 1e4, color=sp.BLUE, label='交叉拟合，正确的基')
b.axhline(0, color=sp.INK2, lw=.7); b.set_xlabel('收入（万美元）'); b.set_ylabel('资格的平均效应（万美元）'); b.set_ylim(-1.2, 7.6); b.legend(loc='upper left'); fig.tight_layout(w_pad=1.8); sp.save(fig, O + '401k')

# 3 三种学习器（Wager 数值例子，改变倾向评分的倾斜程度）
f = Path(D + 'learners.csv')
if f.exists():
    s = pd.read_csv(f); fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.8))
    for m, c, k, l in [('T', sp.VERMILLION, 's', 'T-学习器'), ('DR', sp.ORANGE, '^', 'DR-学习器'), ('R', sp.BLUE, 'o', 'R-学习器')]:
        for ax, v in [(a, 'rmse'), (b, 'gap')]:
            g = s[s.method == m].groupby('k')[v].agg(['mean', 'std']); ax.errorbar(g.index + {'T': -.03, 'DR': 0, 'R': .03}[m], g['mean'], yerr=g['std'], fmt=k + '-', color=c, ms=4.5, label=l)
    b.axhline(1, color=sp.GREEN, ls='--', lw=1); b.text(-.05, 1.01, '真值', color=sp.GREEN, va='bottom', ha='left')
    for ax in (a, b): ax.set_xticks([0, .5, 1, 1.5]); ax.set_xlabel(r'倾向评分的倾斜程度 $k$')
    a.set_ylabel('CATE 的均方根误差'); b.set_ylabel(r'$X_2+X_3>0$ 与 $\leq 0$ 两部分的效应之差'); a.legend(); fig.tight_layout(w_pad=2); sp.save(fig, O + 'learners')

# 4 NHEFS：亚组效应与 CATE 估计值的分布
G = pd.read_csv(D + 'nhefs_gate.csv'); T = pd.read_csv(D + 'nhefs_cate.csv'); fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 3), gridspec_kw=dict(width_ratios=[1.35, 1])); y, yt = 0, []
for i, g in G.iterrows():
    if i in (1, 3, 6): y -= .5
    a.errorbar(g.est, y, xerr=1.96 * g.se, fmt='D' if i == 0 else 'o', color=sp.INK if i == 0 else sp.BLUE, ms=4.5); yt.append(y); a.text(7.1, y, f'{g.est:.1f}（{g.lo:.1f}，{g.hi:.1f}）', va='center', fontsize=7.5); y -= 1
a.axvline(G.est[0], color=sp.INK2, ls='--', lw=.8); a.set_yticks(yt); a.set_yticklabels([f'{g.g}（{g.n} 人）' for _, g in G.iterrows()]); a.set_xlim(0, 9.9); a.set_xticks(range(0, 8, 2)); a.grid(axis='y', visible=False); a.set_xlabel('戒烟使体重多增加的 kg 数（95% CI）')
b.hist(T.tau, 30, color=sp.SKY, edgecolor='white', lw=.4); b.axvline(G.est[0], color=sp.INK2, ls='--', lw=.8); b.set_xlabel('每个人的 CATE 估计值（kg）'); b.set_ylabel('人数'); fig.tight_layout(w_pad=1.2); sp.save(fig, O + 'nhefs')
