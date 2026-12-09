"""Q03 的图（教程图 1–4 重画，补充图 4 张）。在卷目录运行：python3 code/supfig_Q03.py（先运行 Q03_its.R、Q03_sim.R）"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3
O, D = 'figures/sup/Q03-', 'code/data/Q03_'; B, V, I2 = sp.BLUE, sp.VERMILLION, sp.INK2
d, p = pd.read_csv(D + 'data.csv'), pd.read_csv(D + 'pred.csv'); pre, post = p.ban == 0, p.ban == 1

def base(ax, y0=0, y1=300):
    ax.axvspan(36.5, 59.8, color='#EEEEEE', lw=0); ax.scatter(d.time, d.rate, s=11, color=I2, alpha=.75, lw=0, zorder=3); ax.set_xticks(np.arange(0, 61, 12) + .5); ax.set_xticklabels([]); ax.set_xticks(np.arange(0, 60, 12) + 6.5, minor=True); ax.set_xticklabels(range(2002, 2007), minor=True); ax.tick_params(axis='x', which='minor', length=0); ax.set_xlim(0, 60.9); ax.set_ylim(y0, y1); ax.grid(False, axis='x')
# 图 1
c = np.polyfit(d.time[d.smokban == 0], np.log(d.rate[d.smokban == 0]), 1); t = np.array([1, 36.5, 59]); fig, ax = plt.subplots(figsize=(5.2, 2.7)); base(ax); ax.plot(t[:2], np.exp(np.polyval(c, t[:2])), color=B, lw=1.7, label='干预前的趋势'); ax.plot(t[1:], np.exp(np.polyval(c, t[1:])), color=B, lw=1.7, ls='--', label='反事实情形'); ax.legend(loc='lower left'); ax.set_ylabel('标准化率（每 10 万人年）'); ax.set_xlabel('年份'); fig.tight_layout(); sp.save(fig, O + 'f1')
# 图 2
u = np.linspace(0, 10, 1001); L = 3 + .22 * u; x = u >= 5; M = [('(a) 水平改变', 1.6 * x), ('(b) 斜率改变', .4 * (u - 5) * x), ('(c) 水平和斜率改变', 1.6 * x + .3 * (u - 5) * x), ('(d) 滞后一段时间的斜率改变', .6 * np.maximum(u - 7, 0)), ('(e) 暂时的水平改变', 1.6 * (x & (u < 7.5))), ('(f) 暂时的斜率改变导致水平改变', 1.6 * np.clip((u - 5) / 2, 0, 1))]
fig, axs = plt.subplots(2, 3, figsize=(6.8, 3.5))
for ax, (n, e) in zip(axs.flat, M): ax.plot(u[x], L[x], color=I2, lw=1, ls=':'); ax.plot(u, L + e, color=B, lw=1.7); ax.axvline(5, color=sp.INK, lw=.8, ls='--'); ax.set_title(n, fontsize=8); ax.set_xticks([]); ax.set_yticks([]); ax.set_ylim(2, 8.6); ax.set_xlabel('时间'); ax.set_ylabel('结局'); ax.grid(False)
fig.tight_layout(); sp.save(fig, O + 'f2')
# 图 3、图 4
fig, ax = plt.subplots(figsize=(5.2, 2.7)); base(ax); ax.plot(p.time[pre], p.m1[pre], color=V, lw=1.7, label='模型预测'); ax.plot(p.time[post], p.m1[post], color=V, lw=1.7); ax.plot(p.time[post], p.m1cf[post], color=V, lw=1.2, ls='--', label='反事实情形'); ax.legend(loc='lower left'); ax.set_ylabel('标准化率（每 10 万人年）'); ax.set_xlabel('年份'); fig.tight_layout(); sp.save(fig, O + 'f3')
fig, ax = plt.subplots(figsize=(5.2, 2.7)); base(ax, 120)
for s in (pre, post): ax.plot(p.time[s], p.m3[s], color=V, lw=1.5, label='含季节的预测' if s is pre else None); ax.plot(p.time[s], p.m3d[s], color=B, lw=1.5, ls='--', label='去除季节后的趋势' if s is pre else None)
ax.legend(loc='lower left', ncol=2); ax.set_ylabel('标准化率（每 10 万人年）'); ax.set_xlabel('年份'); fig.tight_layout(); sp.save(fig, O + 'f4')
# 补充 1：两种参数化
fig, ax = plt.subplots(figsize=(5.6, 2.9)); t = np.linspace(0, 60, 601); b0, b1, b2, b3, T0 = 40, .25, -8, .35, 36; k = t > T0; y = b0 + b1 * t; ax.plot(t[~k], y[~k], color=I2, lw=1.7); ax.plot(t[k], y[k], color=I2, lw=1.1, ls='--'); z = b0 + b2 - b3 * T0 + (b1 + b3) * t; ax.plot(t[k], z[k], color=B, lw=1.8); ax.plot(t[~k], z[~k], color=B, lw=.9, ls=':')
for a, q, l, dx in [(T0, b2, '更正后的 $\\beta_2=%d$：\n$T_0$ 处的水平改变' % b2, 1.2), (0, b2 - b3 * T0, '原式的 $\\beta_2=%.1f$：\n两条线在 $T=0$ 处的差' % (b2 - b3 * T0), 1.2)]: ax.annotate('', (a, b0 + b1 * a + q), (a, b0 + b1 * a), arrowprops=dict(arrowstyle='->', color=V, lw=1.4)); ax.text(*((15, 22.5) if a == 0 else (T0 + 1.2, 34)), l, color=V, va='center', fontsize=8)
ax.axvline(T0, color=sp.INK, lw=.7, ls='--'); ax.set_xlabel('时间 $T$'); ax.set_ylabel('结局 $Y$'); ax.set_xlim(-1.5, 60); ax.set_xticks([0, 12, 24, 36, 48, 60]); ax.grid(False); fig.tight_layout(); sp.save(fig, O + 'param')
# 补充 2：敏感性分析与假想的实施时间
s, q = pd.read_csv(D + 'sens.csv'), pd.read_csv(D + 'plac.csv'); fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 3.3), gridspec_kw=dict(width_ratios=[1.15, 1])); y = -np.arange(len(s)); col = [V if l.startswith('不含趋势') else B for l in s.l]
for i in range(len(s)): a.plot([s.lo[i], s.hi[i]], [y[i]] * 2, color=col[i], lw=1.4); a.plot(s.RR[i], y[i], 'o', color=col[i], ms=4)
a.axvline(1, color=sp.INK, lw=.8); a.set_yticks(y); a.set_yticklabels(s.l, fontsize=7.5); a.set_xlabel('率比（95% 置信区间）'); a.set_title('不同的模型设定'); a.grid(False, axis='y')
b.errorbar(q.t0, q.RR, [q.RR - q.lo, q.hi - q.RR], fmt='o', color=I2, ms=3.8, lw=1.2, label='假想的实施时间'); r = s.iloc[2]; b.errorbar([36], [r.RR], [[r.RR - r.lo], [r.hi - r.RR]], fmt='s', color=V, ms=4.5, lw=1.4, label='实际的实施时间'); b.axhline(1, color=sp.INK, lw=.8); b.set_xlabel('实施前的最后一个月（$T$）'); b.set_ylabel('率比'); b.set_title('安慰剂检验'); b.legend(loc='upper right', fontsize=7.5); b.set_ylim(.8, 1.22); fig.tight_layout(w_pad=1.5); sp.save(fig, O + 'sens')
# 补充 3：残差自相关
def acf(r, m=12): r = r - r.mean(); return [np.sum(r[k:] * r[:len(r) - k]) / np.sum(r**2) for k in range(1, m + 1)]
fig, axs = plt.subplots(2, 2, figsize=(6.4, 4.4)); axs = axs.flat; ci = 1.96 / np.sqrt(len(d))
for ax, v, n in [(axs[0], 'r2', '未调整季节'), (axs[1], 'r3', '调整季节后'), (axs[2], 'r5', '调整季节，并按当月天数折算')]: ax.bar(range(1, 13), acf(d[v].values), width=.5, color=B); ax.axhline(0, color=sp.INK, lw=.8); ax.axhline(ci, color=I2, ls='--', lw=.9); ax.axhline(-ci, color=I2, ls='--', lw=.9); ax.set_ylim(-.55, .55); ax.set_xticks([1, 3, 6, 9, 12]); ax.set_xlabel('滞后（月）'); ax.set_title(n); ax.grid(False, axis='x')
axs[0].set_ylabel('残差的自相关系数'); axs[2].set_ylabel('残差的自相关系数'); r = pd.read_csv(D + 'ar.csv'); c = axs[3]
for v, n, k, m in [('ols', '最小二乘', V, 's'), ('nw', 'Newey–West', I2, '^'), ('gls', 'AR(1) 模型', B, 'o')]: c.plot(r.rho, 100 * r[v], color=k, marker=m, ms=4, label=n)
c.axhline(95, color=sp.INK, ls='--', lw=.8); c.set_xlabel('相邻残差的相关系数'); c.set_ylabel('覆盖率（%）'); c.set_title('模拟：95% 置信区间'); c.set_ylim(60, 100); c.set_xticks([0, .2, .4, .6]); c.legend(loc='lower left', fontsize=7.5); fig.tight_layout(w_pad=1); sp.save(fig, O + 'ac')
