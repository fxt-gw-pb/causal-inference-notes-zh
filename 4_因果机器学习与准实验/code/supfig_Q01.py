"""Q01 补充图。在卷目录运行：python3 code/supfig_Q01.py（先运行 Q01_snow.R、Q01_minwage.R、Q01_panel.R）"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3
O, D = 'figures/sup/Q01-', 'code/data/Q01_'; B, V, I2 = sp.BLUE, sp.VERMILLION, sp.INK2

# 1 Snow 的霍乱数据
s = pd.read_csv(D + 'snow.csv'); g = s.groupby('both')[['pop', 'd49', 'd54']].sum(); r = 1e4 * g[['d49', 'd54']].div(g['pop'], axis=0).values
fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 2.9), gridspec_kw=dict(width_ratios=[1, 1.05]))
a.plot([0, 1], r[0], color=I2, marker='s', ms=5); a.plot([0, 1], r[1], color=B, marker='o', ms=5); cf = r[1, 0] + r[0, 1] - r[0, 0]; a.plot([0, 1], [r[1, 0], cf], color=B, ls='--', lw=1); a.plot(1, cf, 'o', mfc='white', mec=B, ms=5)
a.annotate('', (1.07, r[1, 1]), (1.07, cf), arrowprops=dict(arrowstyle='<->', color=V, lw=1.1)); a.text(1.1, (cf + r[1, 1]) / 2, 'DiD\n%.1f' % (r[1, 1] - cf), color=V, va='center'); a.text(.5, 149, '只由 S&V 供水', color=I2, ha='center'); a.text(.4, 95, '两家公司共同供水', color=B, ha='center')
a.set_xlim(-.15, 1.42); a.set_ylim(70, 160); a.set_xticks([0, 1]); a.set_xticklabels(['1849 年', '1854 年']); a.set_ylabel('霍乱死亡（每万人）'); a.set_title('两组的死亡率')
for k, c, m in [(0, I2, 's'), (1, B, 'o')]:
    q = s[s.both == k]; b.scatter(1e4 * q.d49 / q['pop'], 1e4 * q.d54 / q['pop'], s=q['pop'] / 600, color=c, marker=m, alpha=.75, lw=0, label=['只由 S&V 供水（12 个分区）', '共同供水（16 个分区）'][k])
b.plot([0, 215], [0, 215], color=I2, ls=':', lw=.9); b.set_xlim(0, 215); b.set_ylim(0, 262); b.set_xlabel('1849 年（每万人）'); b.set_ylabel('1854 年（每万人）'); b.set_title('各分区'); b.legend(loc='upper left', fontsize=7.2, markerscale=.8)
fig.tight_layout(w_pad=2); sp.save(fig, O + 'snow')

# 2 平行趋势依赖尺度
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.6)); c, t = np.array([.20, .30]), .40
for k, (p, f, yl) in enumerate(zip(ax, [lambda x: x, np.log], ['风险', '风险的对数'])):
    p.plot([0, 1], f(c), color=I2, marker='s', ms=5, label='对照组'); p.plot([0, 1], f(np.array([t, .5])), color=B, marker='o', ms=5, label='处理组的反事实：风险差相同'); p.plot([0, 1], f(np.array([t, .6])), color=V, marker='^', ms=5, ls='--', label='处理组的反事实：风险比相同'); p.set_xticks([0, 1]); p.set_xticklabels(['处理前', '处理后']); p.set_xlim(-.2, 1.2); p.set_ylabel(yl)
ax[0].set_ylim(.1, .85); ax[0].legend(loc='upper left', fontsize=7.2); ax[0].set_title('原尺度'); ax[1].set_title('对数尺度'); fig.tight_layout(w_pad=2); sp.save(fig, O + 'scale')

# 3 最低工资：各州的安慰剂估计
p = pd.read_csv(D + 'placebo.csv').dropna(subset=['adj']); fig, a = plt.subplots(figsize=(5.6, 2.8)); rng = np.random.default_rng(1); Y = [2002, 2004, 2005, 2006, 2007]
for j, y in enumerate(Y):
    q = p[p.year == y]; z = q[q.state != 'Illinois']; a.scatter(j + rng.uniform(-.13, .13, len(z)), z.adj, s=14, color=I2, alpha=.55, lw=0, label='其他各州（安慰剂）' if j == 0 else None); i = q[q.state == 'Illinois'].adj.iloc[0]; a.plot([j], [i], 'D', color=V, ms=6, label='伊利诺伊州' if j == 0 else None); a.text(j + .2, i, '$P$ = %.2f' % (q.adj.abs() >= abs(i)).mean(), color=V, va='center', fontsize=7.5)
a.axhline(0, color=I2, lw=.8); a.set_xticks(range(5)); a.set_xticklabels(['2002\n（处理前）'] + [str(y) for y in Y[1:]]); a.set_xlim(-.4, 4.7); a.set_ylabel('对数就业的 DiD 估计'); a.legend(loc='upper left', ncol=2); lo, hi = p.adj.min(), p.adj.max(); a.set_ylim(lo - .02, hi + .06); fig.tight_layout(); sp.save(fig, O + 'placebo')

# 4 双向固定效应回归的负权重
h = pd.read_csv(D + 'twfe2.csv'); fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 2.6), gridspec_kw=dict(width_ratios=[1, 1.25]))
for i, (c, m, l) in enumerate([(B, 'o', '早组（第 2 期起）'), (V, '^', '晚组（第 8 期起）')], 1):
    q = h[h.i == i]; a.plot(q.t, q.y, color=c, marker=m, ms=4, label=l); a.plot(q.t, q.y0, color=c, ls=':', lw=1)
a.set_xlabel('时期'); a.set_ylabel('结局'); a.set_xticks(range(1, 11)); a.legend(loc='upper left'); a.set_title('结局（虚线为从未处理时）')
w = h.pivot(index='i', columns='t', values='w').values; e = h.pivot(index='i', columns='t', values='eff').values; W = h.pivot(index='i', columns='t', values='W').values; b.imshow(w, cmap='PuOr_r', norm=TwoSlopeNorm(0, -.4, .4), aspect='auto')
for i in range(2):
    for j in range(10):
        b.text(j, i, '$%.2f$' % w[i, j] + ('\n[%.1f]' % e[i, j] if W[i, j] else ''), ha='center', va='center', fontsize=6.4, color=sp.INK)
        if W[i, j]: b.add_patch(plt.Rectangle((j - .47, i - .46), .94, .92, fill=False, ec=sp.INK, lw=1.1))
b.set_xticks(range(10)); b.set_xticklabels(range(1, 11)); b.set_yticks([0, 1]); b.set_yticklabels(['早组', '晚组']); b.set_xlabel('时期'); b.grid(False); b.set_title('回归的权重，方括号内为处理效应'); fig.tight_layout(w_pad=1.6); sp.save(fig, O + 'twfe'); print('核对：', (w * e).sum())

# 5 DiD 与合成双重差分的重复模拟
r = pd.read_csv(D + 'sdid.csv'); fig, a = plt.subplots(figsize=(5.2, 2.3)); bins = np.linspace(-1, 1.5, 76); a.hist(r.did, bins, color=I2, alpha=.6, label='DiD'); a.hist(r.sdid, bins, color=B, alpha=.75, label='合成双重差分'); a.axvline(-.55, color=V, ls='--', lw=1.2, label='真实值 $-0.55$'); a.axvline(0, color=sp.INK, lw=.7); a.set_xlabel('处理效应的估计'); a.set_ylabel('模拟次数'); a.legend(); fig.tight_layout(); sp.save(fig, O + 'sdid')
