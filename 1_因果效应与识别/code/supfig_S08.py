"""第 8 章的补充图（在卷目录下运行：python3 code/supfig_S08.py）。概率均为假想值，图中的数值由这些概率精确算出。"""
import sys; sys.path.insert(0, 'scripts')
from itertools import product
import numpy as np, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
B = (0, 1); b = lambda p, v: p if v else 1 - p

def model(fig):
    """返回 {(a, l, c, y): 概率}；A 对 Y 没有效应"""
    J = {}
    for w, u, a, l, c, y in product(B, repeat=6):
        p = b(.5, w) * b(.5, u) * b([.1, .6][u], y)
        p *= b([.2, .8][w], a) if fig in ('8.5', '8.6') else b(.5, a)
        pl = {'8.3': .1 + .8 * u, '8.5': .1 + .8 * u, '8.4': .05 + .45 * u + .45 * a, '8.6': .05 + .45 * u + .45 * w}[fig]
        pc = {'8.3': .05 + .4 * l + .4 * a, '8.5': .05 + .4 * l + .4 * w, '8.4': [.1, .8][l], '8.6': [.1, .8][l]}[fig]
        p *= b(pl, l) * b(pc, c); J[a, l, c, y] = J.get((a, l, c, y), 0) + p
    return J
def analyses(J):
    S = lambda f: sum(p for k, p in J.items() if f(*k))
    r = lambda a, l=None: S(lambda A, L, C, Y: A == a and C == 0 and Y == 1 and l in (None, L)) / S(lambda A, L, C, Y: A == a and C == 0 and l in (None, L))
    naive = r(1) / r(0)
    pl = [S(lambda A, L, C, Y: L == l) for l in B]
    strat = sum(r(1, l) * pl[l] for l in B) / sum(r(0, l) * pl[l] for l in B)                      # 各层风险按 L 的总体分布合并
    def ipw(a):
        num = den = 0
        for l in B:
            w = S(lambda A, L, C, Y: A == a and L == l) / S(lambda A, L, C, Y: A == a and L == l and C == 0)
            num += w * S(lambda A, L, C, Y: A == a and L == l and C == 0 and Y == 1); den += w * S(lambda A, L, C, Y: A == a and L == l and C == 0)
        return num / den
    return naive, strat, ipw(1) / ipw(0)
fig, ax = plt.subplots(figsize=(6.0, 2.6)); ax.axhline(1, color=sp.INK2, lw=.9)
sty = [(-.2, sp.CONTEXT, 'o', '只比较未删失者'), (0, sp.VERMILLION, 's', '按 $L$ 分层'), (.2, sp.BLUE, 'D', 'IP 加权')]
for i, f in enumerate(['8.3', '8.4', '8.5', '8.6']):
    v = analyses(model(f)); print(f, [round(x, 3) for x in v])
    for (dx, col, mk, lab), x in zip(sty, v):
        ax.plot([i + dx] * 2, [1, x], color=col, lw=1.5, zorder=1); ax.scatter([i + dx], [x], s=32, color=col, marker=mk, zorder=2, label=lab if i == 0 else None)
        ax.text(i + dx, x + (.018 if x > .9995 else -.018), f'{x:.2f}', ha='center', va='bottom' if x > .9995 else 'top', fontsize=7, color=sp.INK2 if col == sp.CONTEXT else col)
ax.set_xticks(range(4), ['图 8.3', '图 8.4', '图 8.5', '图 8.6']); ax.set_xlim(-.5, 3.5); ax.set_ylim(.62, 1.16); ax.set_ylabel('风险比'); ax.grid(axis='x', visible=False)
ax.legend(loc='upper center', ncol=3, fontsize=7.5)
sp.save(fig, 'figures/sup/S08-select')

# 细节要点 8.2：两种机制
fig, ax = plt.subplots(figsize=(4.6, 2.6)); u = np.linspace(0, .97, 300); q = .1          # q：不具备 U 时由其他原因死亡的概率
OR = (1 - u) * q / (u + (1 - u) * q)
ax.plot(100 * u, OR, color=sp.BLUE, lw=1.8); ax.plot(100 * u, 1 / OR, color=sp.VERMILLION, lw=1.8); ax.axhline(1, color=sp.INK2, lw=.9)
for x in (.1, .5): print('U', x, 'or', round((1 - x) * q / (x + (1 - x) * q), 3), 'and', round((x + (1 - x) * q) / ((1 - x) * q), 2))
ax.set_yscale('log'); ax.set_yticks([.01, .1, 1, 10, 100], ['0.01', '0.1', '1', '10', '100']); ax.minorticks_off(); ax.set_ylim(.002, 500)
ax.text(45, 22, '“与”机制：正关联', color=sp.VERMILLION, fontsize=8, ha='right'); ax.text(45, .03, '“或”机制：负关联', color=sp.BLUE, fontsize=8, ha='right')
ax.set_xlabel('背景因素 $U$ 的患病率（%）'); ax.set_ylabel('死亡者中 $A$ 与 $E$ 的比值比')
sp.save(fig, 'figures/sup/S08-andor')
