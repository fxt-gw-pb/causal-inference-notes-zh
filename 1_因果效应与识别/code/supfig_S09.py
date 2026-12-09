"""第 9 章的补充图（在卷目录下运行：python3 code/supfig_S09.py）。概率均为假想值，图中的数值由这些概率精确算出。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
x = np.linspace(.5, 1, 101)
# (1) 治疗的非差异误分类：Pr[A=1]=.4，风险 .2 对 .1，真实风险比 2
def rr_obs(se, spe, pa=.4, r1=.2, r0=.1):
    ppv = pa * se / (pa * se + (1 - pa) * (1 - spe)); fom = pa * (1 - se) / (pa * (1 - se) + (1 - pa) * spe)
    return (ppv * r1 + (1 - ppv) * r0) / (fom * r1 + (1 - fom) * r0)
# (2) 回忆偏倚：病例对照研究，病例和对照中真实暴露率都是 .3，特异度 .95，病例的灵敏度固定为 .9
def or_obs(se0, se1=.9, p=.3, spe=.95):
    q = lambda se: p * se + (1 - p) * (1 - spe)
    return q(se1) / (1 - q(se1)) / (q(se0) / (1 - q(se0)))
fig, (a, c) = plt.subplots(1, 2, figsize=(6.6, 2.6), gridspec_kw={'wspace': .32})
for spe, col, ls in ((1., sp.BLUE, '-'), (.9, sp.GREEN, '--'), (.7, sp.VERMILLION, '-.')):
    a.plot(100 * x, rr_obs(x, spe), color=col, ls=ls, lw=1.8, label=f'特异度 {spe:.0%}')
a.axhline(2, color=sp.INK2, lw=.9, ls=':'); a.axhline(1, color=sp.INK2, lw=.9); a.text(51, 2.02, '真实值 2', fontsize=7, va='bottom', color=sp.INK2)
a.set_ylim(.9, 2.25); a.set_xlabel('治疗测量的灵敏度（%）'); a.set_ylabel('$A^*$ 与 $Y$ 的风险比'); a.set_title('非差异误分类', fontsize=8.5); a.legend(fontsize=7, loc='lower right', bbox_to_anchor=(1, .06))
c.plot(100 * x, or_obs(x), color=sp.PURPLE if hasattr(sp, 'PURPLE') else sp.VERMILLION, lw=1.8); c.axhline(1, color=sp.INK2, lw=.9); c.text(51, 1.02, '真实值 1', fontsize=7, va='bottom', color=sp.INK2)
c.scatter([90], [1], s=24, color=sp.INK2, zorder=3); c.annotate('与病例相同（90%）', (90, 1), (73, 1.55), fontsize=7, arrowprops=dict(arrowstyle='-', lw=.7, color=sp.INK2))
c.set_ylim(.8, 2.1); c.set_xlabel('对照回忆暴露的灵敏度（%）'); c.set_ylabel('$A^*$ 与 $Y$ 的比值比'); c.set_title('差异误分类（回忆偏倚）', fontsize=8.5)
print('RR', [(s, p, round(rr_obs(s, p), 2)) for s in (.8, .6) for p in (1., .9, .7)], 'OR', [(s, round(or_obs(s), 2)) for s in (.6, .7, .9)])
sp.save(fig, 'figures/sup/S09-misclass')

# (3) 混杂因素有误差：图 9.8，A 对 Y 没有效应；灵敏度 = 特异度 = x
B = (0, 1); b = lambda p, v: p if v else 1 - p
def rd(acc):
    J = {(l, s, A, y): b(.4, l) * b(acc if l else 1 - acc, s) * b([.6, .2][l], A) * b([.05, .30][l], y) for l in B for s in B for A in B for y in B}
    S = lambda f: sum(p for k, p in J.items() if f(*k)); r = lambda A, s=None: S(lambda l, t, a_, y: a_ == A and y and s in (None, t)) / S(lambda l, t, a_, y: a_ == A and s in (None, t))
    return r(1) - r(0), sum((r(1, s) - r(0, s)) * S(lambda l, t, a_, y: t == s) for s in B)
v = np.array([rd(t) for t in x]) * 100
fig, ax = plt.subplots(figsize=(4.6, 2.5)); ax.axhline(0, color=sp.INK2, lw=.9); ax.plot(100 * x, v[:, 0], color=sp.CONTEXT, ls='--', lw=1.5); ax.plot(100 * x, v[:, 1], color=sp.VERMILLION, lw=1.9)
ax.text(99, v[0, 0] - .35, '不调整', ha='right', va='top', fontsize=7.5, color=sp.INK2); ax.text(76, v[50, 1] + 1.0, '调整 $L^*$', ha='right', fontsize=7.5, color=sp.VERMILLION); ax.text(51, .25, '真实值 0', fontsize=7, color=sp.INK2)
ax.set_xlabel('$L^*$ 的灵敏度和特异度（%）'); ax.set_ylabel('风险差（百分点）'); ax.set_ylim(v[0, 0] - 2, 1.5)
print('RD', [(t, [round(100 * z, 1) for z in rd(t)]) for t in (.5, .7, .8, .9, .95, 1)])
sp.save(fig, 'figures/sup/S09-residual')
