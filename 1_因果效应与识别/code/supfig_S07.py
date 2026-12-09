"""第 7 章的补充图（在卷目录下运行：python3 code/supfig_S07.py）。概率均为假想值，图中的数值由这些概率精确算出。"""
import sys; sys.path.insert(0, 'scripts')
from itertools import product
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
b = lambda p, v: p if v else 1 - p

def rd(joint):
    """joint: {(a, l, y): 概率} -> 未调整的风险差、按 L 标准化的风险差"""
    P = lambda f: sum(p for k, p in joint.items() if f(*k))
    risk = lambda a, l=None: P(lambda A, L, Y: A == a and Y == 1 and (l is None or L == l)) / P(lambda A, L, Y: A == a and (l is None or L == l))
    crude = risk(1) - risk(0)
    adj = sum((risk(1, l) - risk(0, l)) * P(lambda A, L, Y: L == l) for l in (0, 1))
    return 100 * crude, 100 * adj
def collapse(gen):
    J = {}
    for (a, l, y), p in gen: J[a, l, y] = J.get((a, l, y), 0) + p
    return J
B = (0, 1)
# 各图中治疗 A 对结局 Y 都没有效应（去掉 A->Y），其余箭头与原书相同
f71 = collapse(((a, l, y), b(.5, l) * b([.2, .7][l], a) * b([.1, .4][l], y)) for a, l, y in product(B, B, B))
f72 = collapse(((a, l, y), b(.5, u) * b([.1, .9][u], l) * b([.2, .7][l], a) * b([.1, .4][u], y)) for u, a, l, y in product(B, B, B, B))
f73 = collapse(((a, l, y), b(.5, u) * b([.1, .9][u], l) * b([.2, .7][u], a) * b([.1, .4][l], y)) for u, a, l, y in product(B, B, B, B))
f74 = collapse(((a, l, y), b(.5, u) * b(.5, v) * b(.05 + .45 * u + .45 * v, l) * b([.1, .9][v], a) * b([.05, .55][u], y)) for u, v, a, l, y in product(B, B, B, B, B))
f75 = collapse(((a, l, y), b(.5, u) * b(.5, v) * b(.05 + .45 * u + .45 * v, l) * b(.05 + .55 * v + .35 * l, a) * b([.05, .55][u], y)) for u, v, a, l, y in product(B, B, B, B, B))
f77 = collapse(((a, l, y), b(.5, u) * b(.5, a) * b(.05 + .45 * u + .45 * a, l) * b([.05, .55][u], y)) for u, a, l, y in product(B, B, B, B))
R = [('图 7.1', f71), ('图 7.2', f72), ('图 7.3', f73), ('图 7.4', f74), ('图 7.5', f75), ('图 7.7', f77)]
fig, ax = plt.subplots(figsize=(6.2, 2.7))
ax.axhline(0, color=sp.INK2, lw=.9)
for i, (n, j) in enumerate(R):
    c, a = rd(j); print(n, round(c, 1), round(a, 1))
    for x, v, col, mk, lab in ((i - .14, c, sp.BLUE, 'o', '不调整'), (i + .14, a, sp.VERMILLION, 's', '调整 $L$')):
        ax.plot([x, x], [0, v], color=col, lw=1.5, zorder=1); ax.scatter([x], [v], s=34, color=col, marker=mk, zorder=2, label=lab if i == 0 else None)
        ax.text(x + (-.08 if col == sp.BLUE else .08), v + (1.3 if v >= -1e-9 else -1.3), f'{abs(v) if abs(v) < .05 else v:.1f}'.replace('-', '$-$'), ha='center', va='bottom' if v >= -1e-9 else 'top', fontsize=7, color=col)
ax.set_xticks(range(6), [n for n, _ in R]); ax.set_xlim(-.5, 5.5); ax.set_ylim(-21, 24); ax.set_ylabel('风险差（百分点）'); ax.grid(axis='x', visible=False)
ax.legend(loc='upper right', ncol=2, fontsize=7.5)
sp.save(fig, 'figures/sup/S07-adjust')

# 双重差分
fig, ax = plt.subplots(figsize=(4.9, 2.75))
c1, c0, y1, y0 = 150, 138, 141, 135            # E[C|A=1], E[C|A=0], E[Y|A=1], E[Y|A=0]
cf = y0 + (c1 - c0)
ax.plot([0, 1], [c0, y0], color=sp.BLUE, marker='o', lw=1.8); ax.plot([0, 1], [c1, y1], color=sp.VERMILLION, marker='o', lw=1.8)
ax.plot([0, 1], [c1, cf], color=sp.VERMILLION, ls='--', lw=1.2); ax.scatter([1], [cf], s=34, facecolor='white', edgecolor=sp.VERMILLION, zorder=3)
for x, v, t, ha in ((0, c1, '150', 'right'), (0, c0, '138', 'right')): ax.text(x - .04, v, t, ha=ha, va='center', fontsize=8)
ax.text(1.04, cf, '147（假如未服药，由假定推出）', va='center', fontsize=7.5, color=sp.INK2)
ax.text(1.04, y1, '141（服药组）', va='center', fontsize=7.5, color=sp.VERMILLION); ax.text(1.04, y0, '135（未服药组）', va='center', fontsize=7.5, color=sp.BLUE)
ax.annotate('', (1, y1 + .5), (1, cf - .5), arrowprops=dict(arrowstyle='->', lw=1, color=sp.INK2)); ax.text(1.04, (y1 + cf) / 2, '效应 $-6$', va='center', fontsize=7.5)
ax.set_xticks([0, 1], ['治疗前 $C$', '治疗后 $Y$']); ax.set_xlim(-.25, 1.95); ax.set_ylim(132, 153); ax.set_yticks([135, 140, 145, 150]); ax.set_ylabel('平均收缩压（mmHg）'); ax.grid(axis='x', visible=False)
sp.save(fig, 'figures/sup/S07-did')
