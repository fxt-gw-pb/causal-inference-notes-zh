"""M01 补充图。在卷目录运行：python3 code/supfig_M01.py"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from pathlib import Path
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3   # FandolHei 是 CFF 字体，按 42 型嵌入时部分阅读器缺字

O = 'figures/sup/M01-'

# 1 正交与非正交：多余参数偏离真值时，总体方程的解怎样变化（例 4.3.1 的系数，D 的残差方差取 1，解析计算）
g = 1 / np.arange(1, 101) ** 2; s2 = 1.; t = np.linspace(-.3, .3, 301)
G2 = (g ** 2).sum()
dl = (s2 + t ** 2 * 2 * G2) / (s2 + t ** 2 * G2)          # eta1 = (1+t)(gamma+beta), eta2 = (1+t)gamma
nv = 1 - t * G2 / (G2 + s2)                               # b = (1+t)beta
fig, ax = plt.subplots(figsize=(4.6, 2.7))
ax.axhline(1, color=sp.CONTEXT, lw=.8); ax.axvline(0, color=sp.CONTEXT, lw=.8)
ax.plot(t, dl, color=sp.BLUE); ax.plot(t, nv, color=sp.VERMILLION, ls='--')
ax.text(.2, 1.075, '剔除后的矩条件（正交）', color=sp.BLUE, ha='right'); ax.text(.1, .875, '朴素矩条件（非正交）', color=sp.VERMILLION, ha='right')
ax.plot(0, 1, 'o', color=sp.INK, ms=4); ax.set_xlabel('多余参数的相对误差 $t$（$t=0$ 为真值）'); ax.set_ylabel(r'目标参数的解 $\alpha(\eta)$')
sp.save(fig, O + 'orth')

# 2 经济增长数据：剔除控制变量前后
d = pd.read_csv('code/data/M01_growth_resid.csv')
fig, axs = plt.subplots(1, 2, figsize=(6.3, 2.7))
for ax, x, y, xl, yl, tt in [(axs[0], d.D, d.Y, '初始人均 GDP（对数）$D$', '年增长率 $Y$', '剔除之前'),
                             (axs[1], d.rd, d.ry, '$D$ 的残差', '$Y$ 的残差', '用 lasso 剔除控制变量之后')]:
    b, a = np.polyfit(x, y, 1); u = np.array([x.min(), x.max()])
    ax.scatter(x, y, s=11, color=sp.SKY, edgecolor=sp.BLUE, lw=.4); ax.plot(u, a + b * u, color=sp.VERMILLION)
    ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(f'{tt}：斜率 {b:.3f}')
fig.tight_layout(w_pad=2); sp.save(fig, O + 'growth')

# 3 偏倚随样本量的变化；4 选中频率；5 工资差距的逐点区间与同时置信带
if Path('code/data/M01_sim_n.csv').exists():
    r = pd.read_csv('code/data/M01_sim_n.csv'); s = pd.read_csv('code/data/M01_sel.csv', index_col=0)
    fig, axs = plt.subplots(1, 2, figsize=(6.3, 2.7), gridspec_kw={'width_ratios': [1, 1.15]})
    ax = axs[0]
    for m, c, l, ls in [('naive', sp.VERMILLION, '单重选择', '--'), ('dl', sp.BLUE, '双重 lasso', '-')]:
        q = r[r.method == m]; ax.plot(q.n, q.ratio, 'o' + ls, color=c, ms=4); ax.text(*((105, 3.0) if m == 'naive' else (105, .62)), l, color=c)
    ax.axhline(0, color=sp.CONTEXT, lw=.8); ax.set_xscale('log'); ax.set_xticks([100, 200, 400, 800]); ax.set_xticklabels([100, 200, 400, 800]); ax.minorticks_off()
    ax.set_xlabel('样本量 $n$（$p=n$）'); ax.set_ylabel('偏倚／标准差'); ax.set_title('偏倚相对于抽样误差的大小')
    ax = axs[1]; x = np.arange(4)
    for k, (col, c, l) in enumerate([('Y.D.W', sp.VERMILLION, '$Y$ 对 $D,W$（单重选择）'), ('Y.W', sp.SKY, '$Y$ 对 $W$'), ('D.W', sp.BLUE, '$D$ 对 $W$')]):
        ax.bar(x + (k - 1) * .27, s.iloc[:4, k], .25, color=c, label=l)
    ax.set_xticks(x); ax.set_xticklabels([f'$W_{j}$' for j in range(1, 5)]); ax.set_ylim(0, 1.55); ax.set_yticks([0, .25, .5, .75, 1]); ax.set_ylabel('被 lasso 选中的频率')
    ax.set_title('$n=100$ 时各控制变量的选中频率'); ax.legend(loc='upper right', fontsize=7.5, ncol=1); fig.tight_layout(w_pad=2); sp.save(fig, O + 'nbias')
if Path('code/data/M01_wage.csv').exists():
    w = pd.read_csv('code/data/M01_wage.csv'); w = w[~w.term.str.contains('exp')]
    nm = {'sex': '女性（主效应）', 'shs': '× 高中未毕业', 'hsg': '× 高中毕业', 'scl': '× 部分大学学历', 'clg': '× 大学本科毕业', 'mw': '× 中西部', 'so': '× 南部', 'we': '× 西部'}
    fig, ax = plt.subplots(figsize=(5.4, 2.9)); y = np.arange(len(w))[::-1]
    ax.axvline(0, color=sp.CONTEXT, lw=.8); ax.hlines(y, w.jlo, w.jhi, color=sp.SKY, lw=1.2, label='95% 同时置信带'); ax.hlines(y, w.lo, w.hi, color=sp.BLUE, lw=3.2, label='95% 逐点置信区间')
    ax.plot(w.est, y, 'o', color='white', mec=sp.INK, ms=4.5, mew=.9); ax.set_yticks(y); ax.set_yticklabels([nm[t.replace(':sex', '').replace('sex:', '')] for t in w.term])
    ax.set_xlabel('对数时薪的系数'); ax.legend(loc='lower left', fontsize=7.5); ax.grid(axis='y', visible=False); sp.save(fig, O + 'wage')
