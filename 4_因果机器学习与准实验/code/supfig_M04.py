"""M04 补充图。在卷目录运行：python3 code/supfig_M04.py"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from pathlib import Path
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3   # FandolHei 是 CFF 字体，按 42 型嵌入时部分阅读器缺字
O = 'figures/sup/M04-'; D = 'code/data/M04_'

# 1 靶向更新：得分与似然、ATE
t = pd.read_csv(D + 'target.csv'); fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.7))
a.plot(t.t, t.score, color=sp.BLUE); a.axhline(0, color=sp.CONTEXT, lw=.8); a.axvline(1, color=sp.INK, lw=.8, ls='--'); a.plot(1, 0, 'o', color=sp.BLUE, ms=5)
a.set_xlabel(r'沿 $\hat\varepsilon$ 方向移动的比例'); a.set_ylabel('加权残差的平均', color=sp.BLUE)
c = a.twinx(); c.plot(t.t, t.ll, color=sp.ORANGE, ls='-.'); c.set_ylabel('平均对数似然', color=sp.ORANGE); c.grid(False); c.spines['right'].set_visible(True)
b.plot(t.t, t.ate, color=sp.BLUE); b.axhline(.1929, color=sp.GREEN, lw=1, ls='--'); b.axvline(1, color=sp.INK, lw=.8, ls='--')
y0, y1 = t.ate.iloc[0], t.ate[(t.t - 1).abs().idxmin()]
b.plot(0, y0, 's', color=sp.VERMILLION, ms=5, clip_on=False); b.annotate(f'初始估计 {y0:.3f}', (0, y0), (9, 2), textcoords='offset points', color=sp.VERMILLION)
b.plot(1, y1, 'o', color=sp.BLUE, ms=5); b.annotate(f'TMLE {y1:.3f}', (1, y1), (7, 4), textcoords='offset points', color=sp.BLUE)
b.text(.03, .1929 - .004, '真值 0.193', color=sp.GREEN, va='top'); b.set_xlabel(r'沿 $\hat\varepsilon$ 方向移动的比例'); b.set_ylabel('ATE 的估计值'); b.set_xlim(0, 2)
fig.tight_layout(w_pad=2); sp.save(fig, O + 'target')

# 2 倾向评分分布（重绘原文图 2；设定同表 27.2 上半部分，真实倾向评分）
r = np.random.default_rng(2); n = 1000; w2 = r.binomial(1, .65, n); w3 = np.rint(r.uniform(0, 4, n)); w4 = np.rint(r.uniform(0, 5, n))
e = 1 / (1 + np.exp(-(-5 + .5 * w2 + .25 * w3 + .6 * w4 + .4 * w2 * w4))); A = r.binomial(1, e); bins = np.arange(0, .86, .05)
fig, ax = plt.subplots(figsize=(4.6, 2.5))
for v, col, l in [(0, sp.BLUE, '联合治疗（$A=0$）'), (1, sp.ORANGE, '单一治疗（$A=1$）')]:
    ax.hist(e[A == v], bins, weights=np.full((A == v).sum(), 100 / (A == v).sum()), color=col, alpha=.5, label=f'{l}，{(A == v).sum()} 人')
ax.set_xlabel(r'倾向评分 $\Pr(A=1\mid W)$'); ax.set_ylabel('占本组的百分比（%）'); ax.legend(); fig.tight_layout(); sp.save(fig, O + 'ps')

# 3 表 27.2 的模拟：ATE 估计值的分布
if Path(D + 'table2.csv').exists():
    s = pd.read_csv(D + 'table2.csv'); fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.9), sharey=True)
    nm = [('gcomp', 'g 计算', sp.CONTEXT), ('aiptw', 'AIPTW', sp.VERMILLION), ('tmle1', 'TMLE-1', sp.ORANGE), ('tmle2', 'TMLE-2', sp.SKY), ('tmle3', 'TMLE-3', sp.BLUE)]
    for ax, k, tr, tt in [(axs[0], 'A', .1929, '两个模型都误设'), (axs[1], 'B', .2236, '处理模型设定正确')]:
        for i, (q, l, c) in enumerate(nm):
            x = s[(s.set == k) & (s.est == q)].ate; p = np.percentile(x, [2.5, 25, 50, 75, 97.5])
            ax.plot(p[[0, 4]], [-i, -i], color=c, lw=1.4); ax.plot(p[[1, 3]], [-i, -i], color=c, lw=5, solid_capstyle='butt'); ax.plot(x.mean(), -i, 'o', color='white', mec=sp.INK, ms=4.5, zorder=5)
        ax.axvline(tr, color=sp.INK, lw=.9, ls='--'); ax.set_title(tt); ax.set_xlabel('ATE 的估计值'); ax.grid(axis='y', visible=False)
    axs[0].set_yticks([-i for i in range(len(nm))]); axs[0].set_yticklabels([l for _, l, _ in nm]); fig.tight_layout(); sp.save(fig, O + 'sim')

# 4 NHEFS 各方法
h = pd.read_csv(D + 'nhefs.csv').set_index('lab'); m = pd.read_csv('code/data/M02_nhefs_IRM.csv', index_col=0); R = [('IP 加权（第 12 章）', 3.4, 2.4, 4.5, sp.CONTEXT), ('标准化（第 13 章）', 3.5, 2.6, 4.5, sp.CONTEXT)]
ci = lambda l, b, s, c: (l, b, b - 1.96 * s, b + 1.96 * s, c)
R += [ci('AIPW，参数模型', *h.loc['AIPW，参数模型', ['est', 'se']], sp.ORANGE), ci('双重机器学习，随机森林（第 25 章）', *m.loc[['est', 'se'], 'forest'], sp.ORANGE), ci('双重机器学习，集成（第 25 章）', *m.loc[['est', 'se'], 'ensemble'], sp.ORANGE),
      ci('TMLE，参数模型', *h.loc['TMLE，参数模型', ['est', 'se']], sp.BLUE), ci('TMLE，Super Learner', *h.loc['TMLE，Super Learner', ['est', 'se']], sp.BLUE)]
fig, ax = plt.subplots(figsize=(6, 2.7))
for i, (l, b_, lo, hi, c) in enumerate(R):
    ax.plot([lo, hi], [-i, -i], color=c, lw=1.5); ax.plot(b_, -i, 'o', color=c, ms=5); ax.text(5.05, -i, f'{b_:.1f} ({lo:.1f}, {hi:.1f})', va='center')
ax.set_yticks([-i for i in range(len(R))]); ax.set_yticklabels([x[0] for x in R]); ax.set_xlim(0, 6.2); ax.set_xticks(range(0, 6)); ax.axvline(0, color=sp.INK, lw=.8); ax.grid(axis='y', visible=False)
ax.set_xlabel('戒烟使体重多增加的 kg 数（95% CI）'); fig.tight_layout(); sp.save(fig, O + 'nhefs')
