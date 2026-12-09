"""M06 补充图。在卷目录运行：python3 code/supfig_M06.py"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3   # FandolHei 是 CFF 字体，按 42 型嵌入时部分阅读器缺字
O, D = 'figures/sup/M06-', 'code/data/M06_'

# 1 三种数据生成模型的重复模拟（M06_learners.R）
m = pd.read_csv(D + 'mse.csv'); L = ['S', 'T', 'X', 'DR', 'R']; col = dict(S=sp.INK2, T=sp.VERMILLION, X=sp.ORANGE, DR=sp.BLUE, R=sp.GREEN)
ttl = ['模型 1：效应为常数，\n处理组占 5%', '模型 2：效应有跳跃，\n处理组占 5%', '模型 3：效应有跳跃，\n处理组占 95%']
fig, axs = plt.subplots(1, 3, figsize=(6.8, 2.5), sharey=True, sharex=True)
for j, ax in enumerate(axs):
    q = np.sqrt(m[m.dgp == j + 1][L]).quantile([.25, .5, .75])
    for i, l in enumerate(L):
        ax.plot(q[l][[.25, .75]], [i, i], color=col[l], lw=2.4, solid_capstyle='butt'); ax.plot(q[l][.5], i, 'o', color=col[l], ms=5.5)
    ax.set_xscale('log'); ax.set_title(ttl[j]); ax.grid(axis='y', visible=False); ax.set_xticks([.01, .03, .1, .3]); ax.set_xticklabels(['0.01', '0.03', '0.1', '0.3']); ax.minorticks_off()
axs[0].set_yticks(range(5)); axs[0].set_yticklabels([l + '-学习器' for l in L]); axs[0].invert_yaxis(); axs[1].set_xlabel('CATE 估计的均方根误差（对数刻度）'); fig.tight_layout(w_pad=1.2); sp.save(fig, O + 'learners')

# 2 协变量偏移：对照组中拟合直线，用于全部人群
r = np.random.default_rng(6); n = 600; z = r.uniform(0, 1, n); mu = lambda z: 1 / (1 + np.exp(-6 * (z - .5))); d = r.uniform(size=n) < mu(z); g = lambda z: 1 + 3 * z ** 2; y = g(z) + r.normal(0, .25, n)
zc, yc, wc = z[~d], y[~d], 1 / (1 - mu(z[~d])); t = np.linspace(0, 1, 401); b0 = np.polyfit(zc, yc, 1); b1 = np.polyfit(zc, yc, 1, w=np.sqrt(wc))
e0, e1 = (np.sqrt(np.mean((np.polyval(b, t) - g(t)) ** 2)) for b in (b0, b1)); print('全人群的均方根误差：不加权 %.2f，加权 %.2f；对照 %d 人，加权后的有效样本量 %.0f' % (e0, e1, len(zc), wc.sum() ** 2 / (wc ** 2).sum()))
fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.6)); p = 1 - mu(t); p = p / p.mean()
a.fill_between(t, p, color=sp.VERMILLION, alpha=.18, lw=0); a.plot(t, p, color=sp.VERMILLION); a.plot(t, np.ones_like(t), color=sp.BLUE); a.text(.03, 2.03, '训练：对照组', color=sp.VERMILLION); a.text(.66, 1.08, '使用：全部人群', color=sp.BLUE); a.set_ylim(0, 2.3); a.set_xlabel('协变量 $Z$'); a.set_ylabel('密度')
b.scatter(zc, yc, s=5, color=sp.CONTEXT, lw=0); b.plot(t, g(t), color=sp.INK, lw=1.6, label='真实曲线 $g_0^C(Z)$'); b.plot(t, np.polyval(b0, t), color=sp.VERMILLION, ls='--', label='不加权的直线'); b.plot(t, np.polyval(b1, t), color=sp.BLUE, label='按密度比加权的直线'); b.set_xlabel('协变量 $Z$'); b.set_ylabel('对照下的结局'); b.legend(loc='upper left')
fig.tight_layout(w_pad=1.8); sp.save(fig, O + 'shift')
