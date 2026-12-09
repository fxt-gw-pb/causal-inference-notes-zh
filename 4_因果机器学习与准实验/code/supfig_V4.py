"""卷四收尾：方法对照森林图和模拟图（在卷目录下运行：先 Rscript code/V4_methods.R 和 code/V4_sim.R，再 python3 code/supfig_V4.py）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
f = lambda v, d=1: f'{v:.{d}f}'.replace('-', '$-$')
# 图 1：NHEFS，同一份数据十种估计
R = pd.read_csv('code/data/V4_methods.csv').set_index('k')
rows = [('crude', '未调整的均数差', sp.INK), ('reg', '结局回归（15.1 节）', sp.BLUE), ('gform', '参数 g 公式（第 13 章）', sp.BLUE), ('ipw', 'IP 加权（第 12 章）', sp.BLUE),
        ('dr', '双重稳健，参数模型（Ding 第 12 章）', sp.BLUE), ('dlasso', '双重 lasso（第 24 章）', sp.VERMILLION), ('plm', 'DML，部分线性模型（第 25 章）', sp.VERMILLION),
        ('irm', 'DML，交互模型（第 25 章）', sp.VERMILLION), ('tmle', 'TMLE 与 Super Learner（第 27 章）', sp.VERMILLION), ('cf', '因果森林（第 28 章）', sp.VERMILLION)]
fig, ax = plt.subplots(figsize=(6.2, 3.5)); n = len(rows); lo, hi = 0, 5.2
for i, (k, l, c) in enumerate(rows):
    y = n - i; r = R.loc[k]
    ax.hlines(y, r.lo, r.hi, color=c, lw=1.5); ax.plot(r.est, y, 's', color=c, ms=5)
    ax.text(hi + 0.15, y, f'{r.est:.2f}（{r.lo:.2f}，{r.hi:.2f}）', va='center', fontsize=8)
ax.set_xlim(lo, hi); ax.set_ylim(0.4, n + 0.6); ax.set_yticks([n - i for i in range(n)], [l for _, l, _ in rows])
ax.set_xlabel('戒烟对 1971–1982 年体重变化的效应（kg）'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/V4-forest'); plt.close(fig)
# 图 2：模拟，真值已知
S = pd.read_csv('code/data/V4_sim.csv').set_index(['sc', 'k'])
rows = [('crude', '未调整的均数差', sp.INK), ('gform', '参数 g 公式', sp.BLUE), ('ipw', 'IP 加权，参数模型', sp.BLUE), ('aipw', 'AIPW，参数模型', sp.BLUE),
        ('plug', '随机森林直接代入', sp.ORANGE), ('dml', 'DML（随机森林，AIPW 得分）', sp.VERMILLION), ('tmle', 'TMLE（同一组随机森林）', sp.VERMILLION), ('cf', '因果森林', sp.VERMILLION)]
n = len(rows); L = (S.bias - 1.96*S.sd).min() - 0.2; H = (S.bias + 1.96*S.sd).max() + 0.2
fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.0), sharey=True, gridspec_kw={'wspace': 0.32})
for ax, sc, t in zip(axs, (1, 2), ('情形 1：参数模型设定正确', '情形 2：参数模型误设')):
    ax.axvline(0, color=sp.INK, lw=0.8)
    for i, (k, l, c) in enumerate(rows):
        y = n - i; r = S.loc[(sc, k)]
        ax.hlines(y, r.bias - 1.96*r.sd, r.bias + 1.96*r.sd, color=c, lw=1.5); ax.plot(r.bias, y, 'o', color=c, ms=4.5)
        ax.text(H + 0.1, y, '—' if pd.isna(r.cover) else f'{100*r.cover:.0f}%', va='center', fontsize=8)
    ax.text(H + 0.1, n + 0.75, '覆盖率', va='center', fontsize=8); ax.set_title(t, loc='left'); ax.set_xlim(L, H); ax.set_ylim(0.4, n + 0.6)
    ax.set_yticks([n - i for i in range(n)], [l for _, l, _ in rows]); ax.set_xlabel('估计值减真值（kg）'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/V4-sim'); plt.close(fig)
