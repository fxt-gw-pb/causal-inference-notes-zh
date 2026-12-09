"""M07 补充图。在卷目录运行：python3 code/supfig_M07.py（第 3、4 张需要 M07_valid.R 的结果）"""
import sys; sys.path.insert(0, 'scripts')
from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3
O, D = 'figures/sup/M07-', 'code/data/M07_'

# 1 校准图的三种情形；2 TOC 与 Qini（CML 的定义：Qini(q) = q TOC(q)）。模拟：效应 = 1 + 0.8U + 0.4V
r = np.random.default_rng(7); n = 20000; U, V, Z = r.normal(size=(3, n)); tau = 1 + .8 * U + .4 * V; s = tau + r.normal(0, 4, n)   # s 为正交信号
M = {'甲：校准良好': (1 + .8 * U, sp.BLUE), '乙：差别被夸大': (1 + 2 * U, sp.ORANGE), '丙：与效应无关': (1 + .8 * Z, sp.VERMILLION)}
def autoc(p, t): o = np.argsort(-p); c = np.cumsum(t[o]) / np.arange(1, n + 1) - t.mean(); return c, c.mean()
fig, axs = plt.subplots(1, 3, figsize=(6.8, 2.55), sharex=True, sharey=True)
for ax, (k, (p, c)) in zip(axs, M.items()):
    g = np.digitize(p, np.quantile(p, [.25, .5, .75])); x = [p[g == j].mean() for j in range(4)]; y = np.array([s[g == j].mean() for j in range(4)]); e = np.array([s[g == j].std() / np.sqrt((g == j).sum()) for j in range(4)])
    b = np.cov(p, s)[0, 1] / p.var(); a = autoc(p, s)[1]; print(k, '斜率 %.2f AUTOC %.2f' % (b, a), np.round(x, 2), np.round(y, 2))
    ax.plot([-2, 4], [-2, 4], color=sp.INK2, lw=.9, ls='--'); ax.axhline(1, color=sp.CONTEXT, lw=.9); ax.errorbar(x, y, 1.96 * e, fmt='o', color=c, ms=5, lw=1.4)
    ax.set_title(k); ax.text(.97, .05, '斜率 $\\beta_1$ = %.1f\nAUTOC = %.1f' % (abs(round(b, 1)), abs(round(a, 1))), transform=ax.transAxes, ha='right', va='bottom'); ax.set_xlim(-2, 4); ax.set_ylim(-1, 3)
axs[0].set_ylabel('分组平均效应的估计'); axs[1].set_xlabel('模型预测的分组平均效应'); fig.tight_layout(w_pad=1); sp.save(fig, O + 'cal')

q = np.arange(1, n + 1) / n; fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.6)); k0 = int(.01 * n)
for l, p, c, ls in [('甲、乙：排序较准确', 1 + .8 * U, sp.BLUE, '-'), ('丁：排序有一些信息', U + 2 * Z, sp.GREEN, '-'), ('丙：排序与效应无关', Z, sp.VERMILLION, '-')]:
    t, A = autoc(p, tau); a.plot(q[k0:], t[k0:], color=c, ls=ls, label=l); b.plot(q, q * t, color=c, ls=ls); print(l, 'AUTOC %.2f Qini 面积 %.3f 最大值在 q=%.2f' % (A, (q * t).mean(), q[np.argmax(q * t)]))
for ax in (a, b): ax.axhline(0, color=sp.INK2, lw=.8); ax.set_xlabel('接受处理的比例 $q$（按预测效应由高到低）'); ax.set_xlim(0, 1)
a.set_ylabel('TOC：平均效应超出 ATE 的部分'); b.set_ylabel('Qini：$q\\times$TOC$(q)$'); a.legend(); fig.tight_layout(w_pad=1.8); sp.save(fig, O + 'toc')

# 3 反复划分：beta1 的估计和 95% 置信区间
fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.8))
for ax, (k, t) in zip(axs, [('401k', '401(k)（9910 人）'), ('nhefs', 'NHEFS（1566 人）')]):
    m = pd.read_csv(D + k + '_split.csv').sort_values('b1').reset_index(drop=True); s = m.b1 / m.b1se > 1.645; x = np.arange(1, len(m) + 1); lo, hi = -3, 5
    for q, c, l in [(~s, sp.SKY, '不显著'), (s, sp.VERMILLION, '单侧 $P<0.05$')]: ax.vlines(x[q], np.clip(m.b1 - 1.96 * m.b1se, lo, hi)[q], np.clip(m.b1 + 1.96 * m.b1se, lo, hi)[q], color=c, lw=.7, label='%s（%d 次）' % (l, q.sum()))
    ax.plot(x, m.b1, color=sp.INK, lw=1.4); ax.axhline(0, color=sp.INK2, lw=.8); ax.axhline(1, color=sp.GREEN, lw=1, ls='--'); ax.set_ylim(lo, hi); ax.set_title(t); ax.set_xlabel('200 次随机划分，按估计值排列'); ax.legend(loc='upper left', fontsize=7.2); ax.grid(axis='x', visible=False); print(k, '超出纵轴的区间', ((m.b1 - 1.96 * m.b1se < lo) | (m.b1 + 1.96 * m.b1se > hi)).sum(), '估计值超出', ((m.b1 < lo) | (m.b1 > hi)).sum())
axs[0].set_ylabel('异质性系数 $\\beta_1$'); fig.tight_layout(w_pad=1.6); sp.save(fig, O + 'split')

# 4 代替原书图 15.15（缺图）：401(k) 的校准图，AUTOC 的 z 值居中的一次划分
g = pd.read_csv(D + '401k_cal.csv'); fig, a = plt.subplots(figsize=(3.6, 2.9)); a.plot([-.2, 3], [-.2, 3], color=sp.INK2, lw=.9, ls='--'); a.errorbar(g.pred, g.est, 1.96 * g.se, fmt='o', color=sp.BLUE, ms=5, lw=1.4); a.axhline((g.est * g.p).sum(), color=sp.CONTEXT, lw=.9)
a.set_xlim(-.1, 2.1); a.set_ylim(-.3, 3.2); a.set_xlabel('各组的平均预测 CATE（万美元）'); a.set_ylabel('各组的 GATE（万美元）'); fig.tight_layout(); sp.save(fig, O + '401kcal')
