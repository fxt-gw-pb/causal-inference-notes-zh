"""配套 C09（孟德尔随机化）的补充图（卷目录下运行：先 Rscript code/C09_mr.R，再 python3 code/supfig_C09.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
d = pd.read_csv('code/data/C09_bmisbp.csv'); s = np.sign(d['beta.exposure']); x, y = s*d['beta.exposure'], s*d['beta.outcome']; m = pd.read_csv('code/data/C09_methods.csv')
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={'width_ratios': [1.25, 1]})
a = ax[0]; a.errorbar(x, y, xerr=d['se.exposure'], yerr=d['se.outcome'], fmt='o', ms=2, color='0.45', ecolor='0.85', lw=0.6, zorder=1); g = np.array([0, x.max()*1.05])
for k, b, i, c, l in [('IVW（乘法随机效应）', None, 0, sp.BLUE, 'IVW'), ('MR-Egger', None, -0.00327, sp.VERMILLION, 'MR-Egger'), ('加权中位数', None, 0, sp.GREEN, '加权中位数')]:
    b = m.loc[m.method == k, 'est'].iloc[0]; a.plot(g, i + b*g, color=c, lw=1.4, label=f'{l}，斜率 {b:.2f}')
a.legend(fontsize=7, frameon=False, loc='lower right'); a.set_xlabel(r'SNP 与 BMI 的关联 $\hat\gamma_j$'); a.set_ylabel(r'SNP 与收缩压的关联 $\hat\Gamma_j$'); a.axhline(0, color='0.8', lw=0.6, zorder=0)
a = ax[1]; n = len(m); cs = [sp.SKY, sp.BLUE, sp.VERMILLION, sp.GREEN, sp.ORANGE]
for j, r in m.iterrows():
    a.plot([r.lo, r.hi], [n-j]*2, color=cs[j], lw=1.6); a.plot(r.est, n-j, 'o', ms=5, color=cs[j]); a.text(1.0, n-j, f'{r.est:.2f}（{r.lo:.2f}，{r.hi:.2f}）', fontsize=7, va='center')
a.set_yticks(range(n, 0, -1)); a.set_yticklabels(m.method, fontsize=7.5); a.axvline(0, color=sp.INK, lw=0.8, ls='--'); a.set_xlim(-0.1, 1.55); a.set_xticks([0, .4, .8]); a.set_ylim(0.4, n+0.6); a.set_xlabel('效应估计值（95% 置信区间）')
fig.tight_layout(); sp.save(fig, 'figures/sup/C09-bmisbp'); plt.close(fig)
# 三种多效性
q = pd.read_csv('code/data/C09_sim.csv'); rng = np.random.default_rng(5); J = 40
fig, ax = plt.subplots(2, 4, figsize=(7.4, 3.5), gridspec_kw={'height_ratios': [1.7, 1]}, sharex='row', sharey='row')
for j, (t, l) in enumerate([('无', '全部有效'), ('平衡', '平衡的多效性'), ('定向', '定向的多效性'), ('相关', '经由混杂因素的多效性')]):
    g = rng.uniform(.03, .12, J); bad = rng.random(J) < .3; al = np.zeros(J); gg = g.copy()
    if t == '平衡': al = bad*rng.normal(0, .03, J)
    if t == '定向': al = bad*rng.uniform(.01, .05, J)
    if t == '相关': u = bad*rng.uniform(.02, .08, J); gg = g + u; al = .6*u
    if t == '无': bad[:] = False
    by = .3*gg + al + rng.normal(0, .004, J); a = ax[0, j]; h = np.array([0, .2])
    a.plot(gg[~bad], by[~bad], 'o', ms=3, color=sp.BLUE); a.plot(gg[bad], by[bad], '^', ms=3.8, color=sp.VERMILLION); a.plot(h, .3*h, color=sp.INK, lw=1, ls='--')
    a.set_title(l, fontsize=8.5); a.set_xlim(0, .2); a.set_ylim(-.06, .13); a.set_xlabel(r'$\hat\gamma_j$', fontsize=8)
    b = ax[1, j]; z = q[q.type == t].set_index('method')
    for i, (k, c) in enumerate([('IVW', sp.BLUE), ('Egger', sp.ORANGE), ('Median', sp.GREEN)]):
        v, e = z.loc[k, 'mean'], z.loc[k, 'sd']; b.plot([v-1.96*e, v+1.96*e], [2-i]*2, color=c, lw=1.8); b.plot(v, 2-i, 'o', color=c, ms=4.5)
    b.axvline(.3, color=sp.INK, ls='--', lw=1); b.set_ylim(-.6, 2.6); b.set_xlim(0, .72); b.set_xlabel('估计值', fontsize=8)
ax[0, 0].set_ylabel(r'$\hat\Gamma_j$'); ax[1, 0].set_yticks([2, 1, 0]); ax[1, 0].set_yticklabels(['IVW', 'MR-Egger', '中位数'], fontsize=7.5)
fig.tight_layout(); sp.save(fig, 'figures/sup/C09-pleio'); plt.close(fig)
