"""M02 补充图。在卷目录运行：python3 code/supfig_M02.py"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from pathlib import Path
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3   # FandolHei 是 CFF 字体，按 42 型嵌入时部分阅读器缺字
O = 'figures/sup/M02-'

# 1 两类偏倚
f = Path('code/data/M02_sim.csv')
if f.exists():
    r = pd.read_csv(f); fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.7))
    for ax, a, b, la, lb, tt in [(axs[0], 'naive_cf', 'orth_cf', '朴素估计', '正交估计', '正则化偏倚（都用交叉拟合）'),
                                 (axs[1], 'deep_full', 'deep_cf', '全样本拟合', '交叉拟合', '过拟合偏倚（都用正交矩条件）')]:
        bins = np.linspace(min(r[a].min(), r[b].min()), max(r[a].max(), r[b].max()), 45)
        for v, c, l in [(a, sp.VERMILLION, la), (b, sp.BLUE, lb)]:
            h, _, _ = ax.hist(r[v], bins, density=True, color=c, alpha=.55, label=l)
        ax.axvline(0, color=sp.INK, lw=.9); ax.set_title(tt); ax.set_xlabel(r'估计值 $-$ 真值'); ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.legend(fontsize=7.5, loc='upper center' if a == 'deep_full' else 'upper left')
        ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    fig.tight_layout(w_pad=2); sp.save(fig, O + 'twobias')

# 2 401(k)：不同学习器与两种模型
fig, ax = plt.subplots(figsize=(5.6, 3.1)); nm = {'lasso': 'lasso', 'tree': '决策树', 'forest': '随机森林', 'boost': 'boosting 树', 'ensemble': '线性集成'}
y = 0; yt, yl = [], []
ax.errorbar(19559, 0, xerr=1.96 * 1413, fmt='D', color=sp.INK2, ms=4, capsize=0); yt.append(0); yl.append('不调整')
for w, c, t in [('PLM', sp.BLUE, '部分线性模型'), ('IRM', sp.VERMILLION, '交互模型')]:
    A = pd.read_csv(f'code/data/M02_401k_{w}.csv', index_col=0); y -= .6
    for k in nm:
        y -= 1; ax.errorbar(A.loc['est', k], y, xerr=1.96 * A.loc['se', k], fmt='o', color=c, ms=4.5, label=t if k == 'lasso' else None); yt.append(y); yl.append(nm[k])
ax.set_yticks(yt); ax.set_yticklabels(yl); ax.axvline(0, color=sp.CONTEXT, lw=.8); ax.set_xlim(-500, 23500); ax.grid(axis='y', visible=False)
ax.set_xlabel('401(k) 参与资格对净金融资产的效应（美元）'); ax.legend(loc='lower right', fontsize=8); sp.save(fig, O + '401k')

# 3 达尔富尔：偏倚的等高线与已测协变量的基准
d = pd.read_csv('code/data/M02_darfur.csv'); fig, ax = plt.subplots(figsize=(4.8, 3.1))
ax.plot(d.rd2, d.zero, color=sp.VERMILLION); ax.plot(d.rd2, d.base, color=sp.BLUE, ls='--')
ax.fill_between(d.rd2, d.zero, 1, color=sp.VERMILLION, alpha=.10, lw=0); ax.set_xlim(0, .3); ax.set_ylim(0, .5)
ax.plot(.0091, .109, 'o', color=sp.INK, ms=4.5); ax.annotate('性别的强度', (.0091, .109), (.028, .155), arrowprops=dict(arrowstyle='-', color=sp.INK2, lw=.6), va='center')
ax.text(.125, .30, '偏倚足以使效应变为 0', color=sp.VERMILLION); ax.text(.135, .035, '偏倚 = 0.0236', color=sp.BLUE, va='bottom')
ax.set_xlabel('未观测混杂与处理的偏 $R^2$'); ax.set_ylabel('未观测混杂与结局的偏 $R^2$'); sp.save(fig, O + 'darfur')
