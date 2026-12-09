"""第 3 章的补充图（在卷目录下运行：python3 code/supfig_S03.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
TR, UN = sp.VERMILLION, sp.BLUE

# ---- 图 1：假定与识别（表 3.1 的因果风险差） ----
row = [('不作可交换性假定', -0.45, 0.55, None), ('边际可交换性', None, None, 7/13 - 3/7), ('条件可交换性（给定 $L$）', None, None, 0.0)]
fig, ax = plt.subplots(figsize=(5.4, 1.75))
for k, (t, lo, hi, pt) in enumerate(row):
    y = 2 - k
    if pt is None:
        ax.plot([lo, hi], [y, y], color=sp.CONTEXT, lw=5, solid_capstyle='butt')
        ax.text(lo - .02, y, f'${lo:.2f}$', ha='right', va='center', fontsize=7.5); ax.text(hi + .02, y, f'${hi:.2f}$', ha='left', va='center', fontsize=7.5)
    else:
        ax.plot(pt, y, 'o', color=sp.BLUE, ms=7); ax.text(pt + .035, y, f'${pt:.2f}$', va='center', fontsize=7.5)
ax.axvline(0, color=sp.INK, lw=0.8)
ax.set_yticks([2, 1, 0], [r[0] for r in row]); ax.set_ylim(-.6, 2.6); ax.set_xlim(-.65, .75); ax.set_xlabel('因果风险差'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/S03-identify'); plt.close(fig)

# ---- 图 2：正性 ----
rng = np.random.default_rng(3); n = 260
age = rng.uniform(30, 90, n)
def panel(ax, p, title, zone):
    a = rng.random(n) < p(age)
    for g, c, y0, l in [(a, TR, 1, '接受治疗'), (~a, UN, 0, '未接受治疗')]:
        ax.scatter(age[g], y0 + rng.uniform(-.28, .28, g.sum()), s=6, color=c, alpha=.6, lw=0)
    for z in zone: ax.axvspan(*z, color=sp.LIGHT, alpha=.45, lw=0, zorder=0)
    ax.set_yticks([1, 0], ['接受治疗', '未接受治疗']); ax.set_ylim(-.6, 1.6); ax.set_xlim(30, 90); ax.set_xlabel('年龄（岁）'); ax.set_title(title, fontsize=8); ax.grid(False)
fig, axes = plt.subplots(1, 3, figsize=(6.6, 1.9), sharey=True, gridspec_kw={'wspace': .12})
panel(axes[0], lambda x: .25 + .5 * (x - 30) / 60, '正性成立', [])
panel(axes[1], lambda x: np.where(x < 75, .25 + .5 * (x - 30) / 60, 0), '结构性违背', [(75, 90)])
rng = np.random.default_rng(11); n = 24; age = np.r_[rng.uniform(30, 57, 14), rng.uniform(71, 88, 10)]
a2 = np.r_[rng.random(14) < .5, np.ones(10, bool)]
n = 24
for g, c, y0 in [(a2, TR, 1), (~a2, UN, 0)]: axes[2].scatter(age[g], y0 + rng.uniform(-.2, .2, g.sum()), s=12, color=c, alpha=.8, lw=0)
axes[2].axvspan(70, 90, color=sp.LIGHT, alpha=.45, lw=0, zorder=0)
axes[2].set_xlim(30, 90); axes[2].set_xlabel('年龄（岁）'); axes[2].set_title('随机性违背（样本小）', fontsize=8); axes[2].grid(False)
sp.save(fig, 'figures/sup/S03-positivity'); plt.close(fig)
