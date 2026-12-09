"""第 5 章的补充图（在卷目录下运行：python3 code/supfig_S05.py）。"""
import sys; sys.path.insert(0, 'scripts')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import sci_palette as sp
sp.apply()

# ---- 图 1：表 5.2 的 16 种反应类型，按对加性交互作用的贡献分组 ----
T = {k + 1: tuple(int(c) for c in format(15 - k, '04b')) for k in range(16)}     # 各列依次为 (a,e) = 11, 01, 10, 00
d = {k: v[0] - v[1] - v[2] + v[3] for k, v in T.items()}
groups = [0, 1, 2, -1, -2]
col = {0: sp.CONTEXT, 1: sp.ORANGE, 2: sp.VERMILLION, -1: sp.SKY if hasattr(sp, 'SKY') else '#56B4E9', -2: sp.BLUE}
name = {0: '0', 1: '+1', 2: '+2', -1: '\N{MINUS SIGN}1', -2: '\N{MINUS SIGN}2'}
rows = ['$Y^{a=1,e=1}$', '$Y^{a=0,e=1}$', '$Y^{a=1,e=0}$', '$Y^{a=0,e=0}$']
fig, ax = plt.subplots(figsize=(6.8, 2.35)); x = 0
for g in groups:
    ks = [k for k in T if d[k] == g]; x0 = x
    for k in ks:
        for r in range(4):
            y = 3 - r
            ax.add_patch(Rectangle((x + .06, y + .06), .88, .88, facecolor=col[g] if T[k][r] else 'white', edgecolor=col[g], lw=.9))
            ax.text(x + .5, y + .5, T[k][r], ha='center', va='center', fontsize=7.5, color=('white' if g in (0, 2, -2) else sp.INK) if T[k][r] else sp.INK2)
        ax.text(x + .5, 4.12, str(k), ha='center', va='bottom', fontsize=7.5); x += 1
    ax.plot([x0 + .08, x - .08], [-.18, -.18], color=col[g], lw=1.6, solid_capstyle='butt')
    ax.text((x0 + x) / 2, -.32, f'${name[g]}$'.replace('\N{MINUS SIGN}', '-'), ha='center', va='top', fontsize=8.5)
    x += .5
for r, t in enumerate(rows): ax.text(-.25, 3.5 - r, t, ha='right', va='center', fontsize=8)
ax.text(-.25, 4.12, '类型', ha='right', va='bottom', fontsize=7.5); ax.text(-.25, -.32, '贡献', ha='right', va='top', fontsize=7.5)
ax.set_xlim(-2.2, x); ax.set_ylim(-1, 4.8); ax.axis('off')
sp.save(fig, 'figures/sup/S05-types'); plt.close(fig)

# ---- 图 2：石棉、吸烟与肺癌（Hammond 等，1979） ----
R = {'00': 11.3, '10': 58.4, '01': 122.6, '11': 601.6}
add, mul = R['10'] + R['01'] - R['00'], R['10'] * R['01'] / R['00']
fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.7), gridspec_kw={'width_ratios': [1.45, 1], 'wspace': .1})
ax = axes[0]; lab = ['都不暴露', '只接触\n石棉', '只吸烟', '石棉\n加吸烟']
ax.bar(range(4), [R['00'], R['10'], R['01'], R['11']], width=.58, color=[sp.CONTEXT, sp.BLUE, sp.GREEN, sp.VERMILLION])
for i, k in enumerate(['00', '10', '01', '11']): ax.text(i, R[k] + 12, f'{R[k]:g}', ha='center', fontsize=7.5)
for v, t, off in [(add, f'相加：{add:.0f}', 0), (mul, f'相乘：{mul:.0f}', 0)]:
    ax.plot([2.62, 3.38], [v, v], color=sp.INK, lw=1.2, ls='--'); ax.text(3.45, v + off, t, fontsize=7.5, va='center', ha='left')
ax.texts[3].set_position((3, R['11'] - 45)); ax.texts[3].set_color('white')
ax.set_xticks(range(4), lab, fontsize=7.5); ax.set_xlim(-.5, 4.35); ax.set_ylim(0, 700); ax.set_ylabel('肺癌死亡率（每 10 万人年）'); ax.grid(axis='x', visible=False)
ax = axes[1]; parts = [('背景', R['00'], sp.CONTEXT), ('石棉', R['10'] - R['00'], sp.BLUE), ('吸烟', R['01'] - R['00'], sp.GREEN), ('两者共同', R['11'] - add, sp.ORANGE)]; b = 0
for t, v, c in parts:
    ax.bar(0, v, bottom=b, width=.5, color=c); ax.text(.32, {'背景': -4, '石棉': 44}.get(t, b + v / 2), f'{t} {v:.0f}', fontsize=7.5, va='center', ha='left'); b += v
ax.set_xlim(-.6, 1.5); ax.set_ylim(0, 700); ax.axis('off'); ax.set_title('石棉加吸烟者死亡率的分解', fontsize=8.5)
sp.save(fig, 'figures/sup/S05-asbestos'); plt.close(fig)
print(d); print(add, mul, (R['11'] - R['01']) / R['11'], (R['11'] - R['10']) / R['11'], R['11'] / R['00'] - R['10'] / R['00'] - R['01'] / R['00'] + 1)
