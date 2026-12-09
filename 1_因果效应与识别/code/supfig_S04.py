"""第 4 章的补充图（在卷目录下运行：python3 code/supfig_S04.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
import sci_palette as sp
sp.apply()
V1, V0 = sp.GREEN, sp.ORANGE

# ---- 图 1：效应修饰与尺度 ----
case = [('表 4.1：两种尺度上都有', (.4, .6), (.6, .4)), ('第二项研究：只在乘性尺度上有', (.8, .9), (.1, .2)), ('另一例：只在加性尺度上有', (.4, .8), (.1, .2))]
fig, axes = plt.subplots(2, 3, figsize=(6.8, 3.9), sharex=True, gridspec_kw={'hspace': .22, 'wspace': .28})
for j, (t, r1, r0) in enumerate(case):
    for i in (0, 1):
        ax = axes[i, j]
        for r, c, l in [(r1, V1, '$V=1$'), (r0, V0, '$V=0$')]:
            ax.plot([0, 1], r, 'o-', color=c, ms=5, label=l)
        ax.set_xlim(-.2, 1.2); ax.set_xticks([0, 1], ['$a=0$', '$a=1$']); ax.grid(axis='x', visible=False)
        if i == 0: ax.set_ylim(0, 1); ax.set_title(t, fontsize=7.8)
        else:
            ax.set_yscale('log'); ax.set_ylim(.07, 1.2); ax.yaxis.set_major_locator(FixedLocator([.1, .2, .5, 1])); ax.yaxis.set_minor_locator(NullLocator()); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
        par = (i == 0 and j == 1) or (i == 1 and j == 2)
        ax.text(.97, .04, '平行' if par else '不平行', transform=ax.transAxes, ha='right', va='bottom', fontsize=7.2, color=sp.INK2)
axes[0, 0].set_ylabel('风险（普通刻度）'); axes[1, 0].set_ylabel('风险（对数刻度）')
axes[0, 0].legend(fontsize=7, loc='upper right', ncol=2, columnspacing=1, handlelength=1.4)
sp.save(fig, 'figures/sup/S04-scales'); plt.close(fig)

# ---- 图 2：平均因果效应随人群构成改变（表 4.1） ----
fig, ax = plt.subplots(figsize=(4.4, 2.3)); p = np.linspace(0, 1, 50)
ax.plot(p, .4 * p - .2, color=sp.BLUE); ax.axhline(0, color=sp.INK, lw=.8)
for x, t, dx, dy, ha in [(0, '男性', .03, .0, 'left'), (.5, '表 4.1 的总体', .03, -.035, 'left'), (1, '女性', -.03, .024, 'right')]:
    ax.plot(x, .4 * x - .2, 'o', color=sp.VERMILLION, ms=6, zorder=3, clip_on=False); ax.text(x + dx, .4 * x - .2 + dy, t, fontsize=7.5, ha=ha, va='center')
ax.set_xlim(0, 1); ax.set_ylim(-.25, .25); ax.set_xlabel('总体中女性的比例'); ax.set_ylabel('平均因果效应（风险差）')
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:.0%}'))
sp.save(fig, 'figures/sup/S04-mix'); plt.close(fig)

# ---- 图 3：同一份数据的几个因果风险比（表 4.3） ----
f = lambda q: (.5 * q + (1 - q) / 3) / (.25 * q + (1 - q) * 2 / 3)
fig, ax = plt.subplots(figsize=(5.4, 2.8)); q = np.linspace(0, 1, 200)
ax.plot(q, f(q), color=sp.LIGHT, lw=2); ax.axhline(1, color=sp.INK, lw=.8)
for x, t, c, dx, dy, ha in [(0, '危重者：0.5（分层）', sp.BLUE, .03, -.035, 'left'), (4/13, '接受治疗者：0.71', sp.INK2, .035, -.06, 'left'), (.4, '整个总体：0.8（标准化、IP 加权）', sp.VERMILLION, .035, -.045, 'left'), (4/7, '未接受治疗者：1.0（匹配）', sp.GREEN, .03, -.085, 'left'), (1, '非危重者：2.0（分层）', sp.BLUE, -.03, 0, 'right')]:
    ax.plot(x, f(x), 'o', color=c, ms=6.5, zorder=3, clip_on=False); ax.text(x + dx, f(x) + dy, t, fontsize=7.5, color=c, ha=ha, va='center')
ax.set_xlim(0, 1); ax.set_ylim(.35, 2.15); ax.set_xlabel('人群中非危重者（$L=0$）的比例'); ax.set_ylabel('因果风险比')
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:.0%}'))
sp.save(fig, 'figures/sup/S04-four-rr'); plt.close(fig)

# ---- 图 4：比值比不可折叠（表 4.4） ----
OR = lambda x, k: k * x / (1 - x + k * x)
fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.75), sharey=True, gridspec_kw={'wspace': .12}); x = np.linspace(.001, .6, 300)
ax = axes[0]
ax.plot(x, 2 * x, color=V0, lw=1.1); ax.plot(x, 3 * x, color=V1, lw=1.1); ax.plot(x, 7/3 * x, color=sp.INK, lw=1, ls='--')
for xx, t, c in [(1/3, '3', V1), (3/7, '2.3', sp.INK), (.5, '2', V0)]: ax.text(xx, 1.012, t, color=c, fontsize=8, ha='center', va='bottom')
ax.set_title('风险比', fontsize=8.5, pad=14)
ax = axes[1]
ax.plot(x, OR(x, 6), color=sp.BLUE, lw=1.2); ax.plot(x, OR(x, .7/.3/(.3/.7)), color=sp.INK, lw=1, ls='--')
ax.text(.585, OR(.585, 6) + .025, '6', color=sp.BLUE, fontsize=8, ha='center'); ax.text(.585, OR(.585, 5.44) - .065, '5.4', color=sp.INK, fontsize=8, ha='center')
ax.set_title('比值比', fontsize=8.5, pad=14)
for ax in axes:
    ax.plot([.2, .4], [.6, .8], color=sp.CONTEXT, lw=1)
    for a, b, c, t, dx, dy, ha in [(.2, .6, V1, '女', -.018, .03, 'right'), (.4, .8, V0, '男', .015, -.055, 'left')]:
        ax.plot(a, b, 'o', color=c, ms=6, zorder=4); ax.text(a + dx, b + dy, t, fontsize=7.5, color=c, ha=ha)
    ax.plot(.3, .7, 'o', color=sp.INK, ms=6, zorder=4); ax.annotate('总体', (.3, .7), (.43, .6), fontsize=7.5, color=sp.INK, va='center', arrowprops=dict(arrowstyle='-', color=sp.INK2, lw=.7, shrinkB=4))
    ax.set_xlim(0, .62); ax.set_ylim(.2, 1); ax.set_xlabel('不迁居者的抑郁风险')
axes[0].set_ylabel('迁居者的抑郁风险')
sp.save(fig, 'figures/sup/S04-collapse'); plt.close(fig)
