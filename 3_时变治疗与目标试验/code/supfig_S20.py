"""第 20 章的补充图（在卷目录下运行：python3 code/supfig_S20.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

# ---- 图：按 L1 分层后，A0 两组的未测 U 分布不同（图 20.3 的结构，治疗对 Y 无作用） ----
rng = np.random.default_rng(20)
n = 400_000
U = rng.normal(size=n)                                 # 免疫损伤，越大越差
A0 = rng.binomial(1, 0.5, n)
L1 = rng.binomial(1, 1 / (1 + np.exp(-(-0.3 - 2.0 * A0 + 2.0 * U))))   # L1 = 1：CD4 低
Y = 60 - 12 * U + rng.normal(0, 5, n)                 # Y 只受 U 影响
fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.3), gridspec_kw={'wspace': 0.35, 'width_ratios': [1, 1, 1.05]})
bins = np.linspace(-3.5, 3.5, 60)
for ax, l in zip(axes[:2], (0, 1)):
    for a, c, lab in ((0, sp.VERMILLION, '$A_0=0$'), (1, sp.BLUE, '$A_0=1$')):
        u = U[(L1 == l) & (A0 == a)]
        ax.hist(u, bins=bins, density=True, histtype='step', color=c, lw=1.3, label=lab)
        ax.axvline(u.mean(), color=c, lw=0.9, ls='--')
    ax.set_title(f'$L_1={l}$（CD4 {"高" if l == 0 else "低"}）', loc='left')
    ax.set_xlabel('未测的 $U$（越大越差）'); ax.set_yticks([])
# 右：各组 Y 的均值
ms = [[Y[(L1 == l) & (A0 == a)].mean() for a in (0, 1)] for l in (0, 1)]
x = np.arange(2)
for j, (a, c) in enumerate(((0, sp.VERMILLION), (1, sp.BLUE))):
    axes[2].bar(x + (j - 0.5) * 0.36, [ms[0][j], ms[1][j]], width=0.34, color=c, label=f'$A_0={a}$')
    for i in range(2):
        axes[2].text(x[i] + (j - 0.5) * 0.36, ms[i][j] + 1, f'{ms[i][j]:.0f}', ha='center', fontsize=6.5)
axes[2].set_xticks(x, ['$L_1=0$', '$L_1=1$']); axes[2].set_ylim(0, 95)
axes[2].set_title('各组 $Y$ 的均值', loc='left'); axes[2].grid(axis='x', visible=False)
axes[2].legend(fontsize=6.5, loc='upper right', ncol=2, bbox_to_anchor=(1.02, 1.0))
sp.save(fig, 'figures/sup/S20-collider')
print([[round(v, 1) for v in r] for r in ms])

# ---- 图：表 20.1 上各种分析给出的“效应”与真值 ----
est = [('未调整', -13.3), ('按 $L_1$ 分层：$L_1=0$', -8), ('按 $L_1$ 分层：$L_1=1$', -8),
       ('回归 $Y\\sim A_0+A_1+L_1$', -8), ('回归 $Y\\sim \\mathrm{cum}(\\bar A)+L_1$：$2\\theta_1$', -8.8),
       ('g 公式（第 21 章）', 0)]
fig, ax = plt.subplots(figsize=(4.8, 2.15))
yy = np.arange(len(est))[::-1]
for y, (lab, v) in zip(yy, est):
    ax.plot([0, v], [y, y], color=sp.LIGHT, lw=2.2, solid_capstyle='butt')
    ax.plot(v, y, 'o', color=sp.GREEN if v == 0 else sp.VERMILLION, ms=5)
    ax.text(v - 0.5 if v < 0 else v + 0.5, y, f'{v:g}', va='center', ha='right' if v < 0 else 'left', fontsize=6.8)
ax.axvline(0, color=sp.INK, lw=0.8)
ax.set_yticks(yy, [e[0] for e in est]); ax.set_xlim(-16, 3)
ax.set_xlabel('“始终治疗”与“从不治疗”的平均结局之差（真值 0）')
ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/S20-estimates')
