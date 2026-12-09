"""Q02 补充图。在卷目录运行：python3 code/supfig_Q02.py（先运行 Q02_rd.R）"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(8.5); plt.rcParams['pdf.fonttype'] = 3
O, D = 'figures/sup/Q02-', 'code/data/Q02_'; B, V, I2 = sp.BLUE, sp.VERMILLION, sp.INK2

# 1 识别：观察到的与反事实的回归函数
x = np.linspace(-1, 1, 201); f0 = lambda x: .9 + .9 * x - .25 * x**2; f1 = lambda x: 1.5 + .5 * x + .35 * x**2; fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 2.75)); l, r = x < 0, x >= 0
a.plot(x[l], f0(x[l]), color=I2, label='$E\\{Y(0)\\mid X\\}$'); a.plot(x[r], f0(x[r]), color=I2, ls=':'); a.plot(x[r], f1(x[r]), color=B, label='$E\\{Y(1)\\mid X\\}$'); a.plot(x[l], f1(x[l]), color=B, ls=':'); a.axvline(0, color=sp.INK, lw=.7); a.annotate('', (0, f1(0)), (0, f0(0)), arrowprops=dict(arrowstyle='<->', color=V, lw=1.3)); a.text(-.05, 1.2, '$\\tau(x_0)$', color=V, ha='right', va='center'); a.set_title('$Y(0)$、$Y(1)$ 的均值都连续'); a.legend(loc='upper left')
g0 = f0(x) + .35 * (x >= 0); b.plot(x[l], g0[l], color=I2); b.plot(x[r], g0[r], color=I2, ls=':'); b.plot(x[r], f1(x[r]) + .35, color=B); b.plot(x[l], f1(x[l]) , color=B, ls=':'); b.axvline(0, color=sp.INK, lw=.7); b.annotate('', (0, f1(0) + .35), (0, f0(0)), arrowprops=dict(arrowstyle='<->', color=V, lw=1.3)); b.text(-.05, 1.14, '观察到的跳跃', color=V, ha='right', va='center'); b.set_title('断点处另有一个因素同时改变')
for p in (a, b): p.set_xticks([-1, 0, 1]); p.set_xticklabels(['', '$x_0$', '']); p.set_yticks([]); p.set_xlabel('驱动变量 $X$'); p.set_ylim(-.4, 2.9); p.grid(False)
a.set_ylabel('结局的均值'); fig.tight_layout(w_pad=1.5); sp.save(fig, O + 'ident')

# 2 法定饮酒年龄
m = pd.read_csv('../src/ext/Q02/data/mlda.csv').dropna(); t = pd.read_csv(D + 'mlda.csv').set_index('v'); fig, axs = plt.subplots(1, 3, figsize=(6.9, 2.6))
for ax, (v, n) in zip(axs, [('all', '全部死因'), ('mva', '机动车事故'), ('internal', '内因（疾病）')]):
    ax.scatter(m.agecell, m[v], s=10, color=I2, alpha=.7, lw=0)
    for s in (m.agecell < 21, m.agecell >= 21): c = np.polyfit(m.agecell[s], m[v][s], 1); u = np.array([19, 21] if m.agecell[s].max() < 21 else [21, 23]); ax.plot(u, np.polyval(c, u), color=B, lw=1.6)
    ax.axvline(21, color=sp.INK, lw=.7, ls='--'); ax.set_title('%s\n%.1f（%.1f，%.1f）' % (n, t.est[v], t.lo[v], t.hi[v])); ax.set_xlabel('年龄（岁）'); ax.set_xticks([19, 20, 21, 22, 23])
axs[0].set_ylabel('死亡（每 10 万人年）'); fig.tight_layout(w_pad=1); sp.save(fig, O + 'mlda')

# 3 带宽：偏倚与方差（模拟）
s = pd.read_csv(D + 'sim.csv'); fig, (a, b, c) = plt.subplots(1, 3, figsize=(6.9, 2.55)); r = np.random.default_rng(3); X = r.uniform(-1, 1, 1000); f = lambda x: np.sin(2.2 * x) + .5 * x**2 + .3 * (x >= 0); Y = f(X) + r.normal(0, .3, 1000); a.scatter(X, Y, s=3, color=sp.CONTEXT, lw=0); u = np.linspace(-1, 1, 400)
for k in (u < 0, u >= 0): a.plot(u[k], f(u[k]), color=sp.INK, lw=1.3)
for h, col in [(1, V), (.3, B)]:
    for k in ((X < 0) & (X >= -h), (X >= 0) & (X <= h)): q = np.polyfit(X[k], Y[k], 1); w = np.array([-h, 0] if X[k].max() < 0 else [0, h]); a.plot(w, np.polyval(q, w), color=col, lw=1.6, ls='--')
a.set_xlabel('驱动变量 $X$'); a.set_ylabel('结局 $Y$'); a.set_title('一份模拟数据'); a.text(.98, .04, '虚线：红 $h=1$，蓝 $h=0.3$', transform=a.transAxes, ha='right', fontsize=7, bbox=dict(fc='white', ec='none', pad=1.2), zorder=9)
for v, l, col, k in [('bias', '偏倚', V, 's'), ('sd', '标准差', B, 'o'), ('rmse', '均方根误差', sp.INK, '^')]: b.plot(s.h, s[v], color=col, marker=k, ms=3.8, label=l)
b.set_xlabel('带宽 $h$'); b.legend(); b.set_title('估计量的误差'); b.set_ylim(0); c.plot(s.h, 100 * s['cov'], color=B, marker='o', ms=3.8); c.axhline(95, color=I2, ls='--', lw=.9); c.set_xlabel('带宽 $h$'); c.set_ylabel('覆盖率（%）'); c.set_title('95% 置信区间的覆盖率'); c.set_ylim(-3, 103); fig.tight_layout(w_pad=1); sp.save(fig, O + 'bw')

# 4 意大利助学金：模糊断点
d = pd.read_csv(D + 'italy.csv'); fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.6))
for ax, v, t in [(axs[0], 'D', '获得助学金的比例'), (axs[1], 'y', '辍学的比例')]:
    ax.scatter(d.x, d[v], s=d.n / 14, color=I2, alpha=.7, lw=0)
    for k in (d.x < 0, d.x >= 0): q = np.polyfit(d.x[k], d[v][k], 1, w=np.sqrt(d.n[k])); w = np.array([-1, 0] if d.x[k].max() < 0 else [0, 1]); ax.plot(w, np.polyval(q, w), color=B, lw=1.6)
    ax.axvline(0, color=sp.INK, lw=.7, ls='--'); ax.set_title(t); ax.set_xlabel('驱动变量（(15000 − 收入)/5000）'.replace('−', '-')); ax.set_ylim(0, .6)
fig.tight_layout(w_pad=2); sp.save(fig, O + 'italy')
