"""M08 补充图。在卷目录运行：python3 code/supfig_M08.py（先运行 M08_sim.R、M08_actg.R）"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3; plt.rcParams['hatch.linewidth'] = .5
O, D = 'figures/sup/M08-', 'code/data/M08_'

# 1 策略类：总体中的三种最优策略
g = pd.read_csv(D + 'grid.csv'); m = int(np.sqrt(len(g))); x = np.sort(g.x1.unique()); f = lambda c: g.pivot(index='x2', columns='x1', values=c).values; T = f('tau'); opt = np.maximum(T, 0).mean()
fig, axs = plt.subplots(1, 3, figsize=(6.8, 2.65), sharey=True, layout='constrained')
for ax, (t, P) in zip(axs, [('不受限制', (T > 0) * 1), ('线性规则', f('lin')), ('深度为 2 的决策树', f('tree'))]):
    im = ax.imshow(T, origin='lower', extent=(-1, 1, -1, 1), cmap='RdBu_r' if False else 'PuOr', vmin=-1.8, vmax=1.8, aspect='equal'); ax.contourf(x, x, P, levels=[.5, 1.5], colors='none', hatches=['////']); ax.contour(x, x, P, levels=[.5], colors=sp.INK, linewidths=1.2); ax.contour(x, x, T, levels=[0], colors=sp.INK2, linewidths=.9, linestyles='--')
    v = (P * T).mean(); print(t, '收益 %.3f 占最优 %.1f%% 处理比例 %.2f' % (v, 100 * v / opt, P.mean())); ax.set_title('%s\n收益 %.2f' % (t, v)); ax.set_xlabel('$x_1$'); ax.grid(False); ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1])
axs[0].set_ylabel('$x_2$'); fig.colorbar(im, ax=axs, shrink=.8, label='CATE'); sp.save(fig, O + 'class')

# 2 遗憾与样本量；样本内估计的乐观偏倚
s = pd.read_csv(D + 'sim.csv'); a = s.groupby('n').mean(); e = s.groupby('n').sem(); bT = (s.true_in + s.aipw).mean(); fig, (p, q) = plt.subplots(1, 2, figsize=(6.6, 2.7)); n = a.index.values
for c, l, k, mk in [('ipw', 'IPW 价值', sp.VERMILLION, 's'), ('aipw', 'AIPW 价值', sp.BLUE, 'o')]: p.errorbar(n, a[c], 1.96 * e[c], color=k, marker=mk, ms=4.5, label=l)
r = a.aipw.iloc[0] * np.sqrt(n[0] / n); p.plot(n, r, color=sp.INK2, ls=':', label='按 $1/\\sqrt{n}$ 下降'); p.set_xscale('log'); p.set_yscale('log'); p.set_xticks(n); p.set_xticklabels(n, rotation=35); p.set_yticks([.01, .02, .05, .1, .2]); p.set_yticklabels(['0.01', '0.02', '0.05', '0.1', '0.2']); p.minorticks_off(); p.set_xlabel('样本量 $n$'); p.set_ylabel('平均遗憾'); p.legend()
q.errorbar(n, a.est_in, 1.96 * e.est_in, color=sp.ORANGE, marker='^', ms=5, label='用学习数据估计的收益'); q.errorbar(n, a.true_in, 1.96 * e.true_in, color=sp.BLUE, marker='o', ms=4.5, label='真实收益'); q.axhline(bT, color=sp.INK2, ls='--', lw=.9, label='策略类中的最优值'); q.set_xscale('log'); q.set_xticks(n); q.set_xticklabels(n, rotation=35); q.minorticks_off(); q.set_ylim(0); q.set_xlabel('样本量 $n$'); q.set_ylabel('所学策略的收益'); q.legend()
fig.tight_layout(w_pad=1.8); sp.save(fig, O + 'regret'); print(a.round(4).T)
