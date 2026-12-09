"""第 2 章的补充图（在卷目录下运行：python3 code/supfig_S02.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch, Circle
import sci_palette as sp
sp.apply()
TR, UN = sp.VERMILLION, sp.BLUE            # 接受治疗 / 未接受治疗（与第 1 章一致）
C1, C0 = sp.PURPLE, sp.LIGHT               # L=1 危重 / L=0 非危重

# ---- 图 1：随机化与样本量 ----
rng = np.random.default_rng(2)
fig, ax = plt.subplots(figsize=(5.2, 2.3))
for k, n in enumerate([20, 200, 2000]):
    d = []
    while len(d) < 300:
        L = rng.random(n) < 0.6; A = rng.random(n) < 0.5
        if 0 < A.sum() < n: d.append(L[A].mean() - L[~A].mean())
    ax.scatter(d, k + rng.uniform(-0.28, 0.28, 300), s=5, color=sp.BLUE, alpha=0.45, lw=0)
ax.axvline(0, color=sp.INK, lw=1)
ax.set_yticks([0, 1, 2], ['$n=20$', '$n=200$', '$n=2000$']); ax.set_ylim(-0.5, 2.5); ax.set_xlim(-0.8, 0.8)
ax.set_xlabel('两组危重者比例之差（接受治疗组减去未接受治疗组）'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/S02-balance'); plt.close(fig)

# ---- 图 2：可交换性与独立性，四种情形 ----
fig, axes = plt.subplots(2, 2, figsize=(6.2, 3.7), sharex=True, sharey=True, gridspec_kw={'hspace': 0.38, 'wspace': 0.12})
case = {(0, 0): ((.5, .5), (.5, .5)), (0, 1): ((.6, .3), (.6, .3)),
        (1, 0): ((.62, .62), (.38, .38)), (1, 1): ((.7, .4), (.4, .1))}   # (A=1 组的 (a=0,a=1), A=0 组的)
for (i, j), (g1, g0) in case.items():
    ax = axes[i, j]; off = 0.012 if i == 0 else 0
    for g, c, obs, s in [(g1, TR, 1, off), (g0, UN, 0, -off)]:
        ax.plot([0, 1], np.array(g) + s, color=c, lw=1.5)
        for x in (0, 1):
            ax.plot(x, g[x] + s, 'o', ms=6.5, mfc=c if x == obs else 'white', mec=c, mew=1.4, zorder=3)
    dif = g1[1] - g0[0]
    ax.set_title(['没有因果效应', '有因果效应'][j] + ('，' + ['可交换', '不可交换'][i]), fontsize=8)
    ax.text(0.5, 0.93, f'关联风险差 ${dif:+.2f}$；因果风险差 ${np.mean([g1[1]-g1[0], g0[1]-g0[0]]):+.2f}$'.replace('+0.00', '0').replace('-0.00', '0'),
            transform=ax.transAxes, ha='center', va='top', fontsize=7.2, color=sp.INK2)
    ax.set_xlim(-0.2, 1.2); ax.set_ylim(0, 0.92); ax.set_xticks([0, 1], ['$a=0$', '$a=1$']); ax.grid(axis='x', visible=False)
for ax in axes[:, 0]: ax.set_ylabel('风险')
h = [plt.Line2D([], [], color=TR, lw=1.5, label='$A=1$ 组'), plt.Line2D([], [], color=UN, lw=1.5, label='$A=0$ 组'),
     plt.Line2D([], [], ls='', marker='o', mfc=sp.INK2, mec=sp.INK2, label='可观测'), plt.Line2D([], [], ls='', marker='o', mfc='white', mec=sp.INK2, label='不可观测')]
fig.legend(handles=h, loc='lower center', ncol=4, fontsize=7.5, bbox_to_anchor=(0.5, -0.07))
sp.save(fig, 'figures/sup/S02-four-cases'); plt.close(fig)

# ---- 图 3：标准化 —— 宽为权重，高为风险 ----
risk = (0.25, 2 / 3)
pan = [('接受治疗者\n（粗风险）', 4 / 13, '7/13 = 0.54'), ('未接受治疗者\n（粗风险）', 4 / 7, '3/7 = 0.43'), ('以整个总体为标准\n（两组相同）', 0.4, '0.50')]
fig, axes = plt.subplots(1, 3, figsize=(6.4, 2.35), sharey=True, gridspec_kw={'wspace': 0.14})
for ax, (t, w0, r) in zip(axes, pan):
    ax.add_patch(Rectangle((0, 0), w0, risk[0], facecolor=C0)); ax.add_patch(Rectangle((w0, 0), 1 - w0, risk[1], facecolor=C1, alpha=.75))
    m = w0 * risk[0] + (1 - w0) * risk[1]
    ax.plot([0, 1], [m, m], color=sp.INK, lw=1.2, ls='--'); ax.text(0.02, m + 0.015, f'总风险 {r}', fontsize=7.5, va='bottom')
    ax.text(w0 / 2, 0.03, f'{w0:.0%}', ha='center', fontsize=7.5); ax.text((1 + w0) / 2, 0.03, f'{1-w0:.0%}', ha='center', fontsize=7.5)
    ax.set_xlim(0, 1); ax.set_ylim(0, 0.8); ax.set_xticks([]); ax.grid(False); ax.set_title(t, fontsize=8)
axes[0].set_yticks([0, 0.25, 2 / 3], ['0', '1/4', '2/3']); axes[0].set_ylabel('死亡风险')
fig.legend(handles=[Patch(color=C0, label='非危重（$L=0$）'), Patch(color=C1, alpha=.75, label='危重（$L=1$）')], loc='lower center', ncol=2, fontsize=7.5, bbox_to_anchor=(0.5, -0.1))
sp.save(fig, 'figures/sup/S02-standardize'); plt.close(fig)

# ---- 图 4：IP 加权前后 ----
L = np.array([0]*8 + [1]*12); A = np.array([0,0,0,0,1,1,1,1,0,0,0,1,1,1,1,1,1,1,1,1]); Y = np.array([0,1,0,0,0,0,0,1,1,1,0,1,1,1,1,1,1,0,0,0])
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.6), gridspec_kw={'wspace': 0.1})
for k, ax in enumerate(axes):
    for a in (0, 1):
        x0 = a * 6.2
        for l in (0, 1):
            idx = np.where((A == a) & (L == l))[0]; idx = idx[np.argsort(Y[idx])]
            w = {(0, 0): 2, (0, 1): 2, (1, 0): 4, (1, 1): 4 / 3}[(l, a)] if k else 1
            y0 = 0 if l == 0 else 3.1
            for q, i in enumerate(idx):
                r = 0.42 * np.sqrt(w) * 0.6
                cx = x0 + (q % 5) * 1.08 + 0.5; cy = y0 + (q // 5) * 1.15 + 0.6
                ax.add_patch(Circle((cx, cy), r, facecolor=(C1 if l else C0), alpha=.85 if l else 1, edgecolor=sp.INK if Y[i] else 'none', lw=1.1))
                if Y[i]: ax.plot(cx, cy, 'x', color=sp.INK, ms=3.5, mew=1)
        n1 = [(3, 9), (12, 12)][k][a]; n = [(7, 13), (20, 20)][k][a]
        ax.text(x0 + 2.6, -0.65, f'{["未接受治疗","接受治疗"][a]}：{n} 人\n危重者 {n1/n:.0%}', ha='center', va='top', fontsize=7.8, color=(UN, TR)[a])
    ax.set_xlim(-0.4, 11.8); ax.set_ylim(-2.2, 6.2); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(['原总体（20 人）', '伪总体（40 人）'][k], fontsize=8.5)
fig.legend(handles=[Patch(color=C0, label='非危重'), Patch(color=C1, alpha=.85, label='危重'), plt.Line2D([], [], ls='', marker='x', color=sp.INK, ms=4, label='死亡')],
           loc='lower center', ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, 0.06))
sp.save(fig, 'figures/sup/S02-ipw'); plt.close(fig)
