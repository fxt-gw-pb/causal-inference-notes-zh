"""第 16 章的补充图（在卷目录下运行：先 Rscript code/S16_iv.R，再 python3 code/supfig_S16.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
# ---- 图 1：不同阈值 ----
t = pd.read_csv('code/data/S16_price.csv')
fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.7), gridspec_kw=dict(width_ratios=[1, 1.5]))
y = np.arange(5, 0, -1); a.barh(y, 100 * t.den, 0.55, color=[sp.BLUE if v > 0 else sp.VERMILLION for v in t.den]); a.axvline(0, color=sp.INK, lw=0.8)
a.set_yticks(y, [f'{k:.2f} 美元（{n}）' for k, n in zip(t.k, 1476 - t.n1.astype(int))]); a.set_xlabel('分母：戒烟比例之差（%）'); a.grid(axis='y', visible=False)
b.hlines(y, t.lo.clip(-120), t.hi.clip(upper=120), color=sp.BLUE, lw=1.4)
for yy, l, h in zip(y, t.lo, t.hi):
    if l < -120: b.plot(-120, yy, '<', color=sp.BLUE, ms=6)
    if h > 120: b.plot(120, yy, '>', color=sp.BLUE, ms=6)
b.plot(t.est, y, 's', color=sp.BLUE, ms=5); b.plot([2.4, 4.5], [0, 0], color=sp.VERMILLION, lw=2); b.plot(3.4, 0, 'D', color=sp.VERMILLION, ms=5); b.axvline(0, color=sp.INK, lw=0.8)
b.set_yticks(list(y) + [0], [f'{k:.2f}' for k in t.k] + ['IP 加权']); b.set_xlabel('戒烟效应的估计值（kg）'); b.set_xlim(-130, 130); b.grid(axis='y', visible=False)
fig.tight_layout(); sp.save(fig, 'figures/sup/S16-price'); plt.close(fig)
# ---- 图 2：依从类型 ----
fig, ax = plt.subplots(figsize=(5.4, 2.1)); parts = [('始终接受者', 19.5, sp.ORANGE), ('依从者', 6.3, sp.GREEN), ('从不接受者', 74.2, sp.SKY)]; x = 0
for l, w, c in parts:
    ax.barh(2, w, 0.62, left=x, color=c, ec='white'); ax.text(x + w / 2, 2 if w > 10 else 2.42, (f'{l}\n{w}%' if w < 70 and w > 10 else f'{l} {w}%'), ha='center', va='center' if w > 10 else 'bottom', fontsize=8); x += w
for yy, q, l in [(1, 25.8, '$Z=1$'), (0, 19.5, '$Z=0$')]:
    ax.barh(yy, q, 0.5, color=sp.VERMILLION, ec='white'); ax.barh(yy, 100 - q, 0.5, left=q, color='#d9d9d9', ec='white'); ax.text(q / 2, yy, f'戒烟 {q}%', ha='center', va='center', color='white', fontsize=8); ax.text(q + (100 - q) / 2, yy, f'未戒烟 {100-q:.1f}%', ha='center', va='center', fontsize=8)
for v in (19.5, 25.8): ax.axvline(v, color=sp.INK, lw=0.7, ls=':')
ax.set_yticks([2, 1, 0], ['依从类型（不可见）', '$Z=1$（可见）', '$Z=0$（可见）']); ax.set_xlim(0, 100); ax.set_ylim(-0.4, 2.8); ax.set_xlabel('占研究总体的百分比'); ax.grid(False)
sp.save(fig, 'figures/sup/S16-strata'); plt.close(fig)
# ---- 图 3：弱工具变量 ----
w = pd.read_csv('code/data/S16_weak.csv'); fig, ax = plt.subplots(1, 3, figsize=(6.8, 2.2), sharex=True)
for x, p, c in zip(ax, (0.5, 0.1, 0.03), (sp.BLUE, sp.GREEN, sp.VERMILLION)):
    q = w[w.pi == p]; x.hist(q.iv, np.linspace(-2, 4, 61), color=c, alpha=0.75, density=True); x.axvline(1, color=sp.INK, ls='--', lw=1); x.axvline(q.ols.median(), color=sp.INK, ls=':', lw=1.2)
    out = ((q.iv < -2) | (q.iv > 4)).mean(); x.set_title(f'$F$ 的中位数 {q.F.median():.1f}\n范围外 {100*out:.0f}%', fontsize=8.5); x.set_yticks([]); x.set_xlim(-2, 4); x.set_xlabel('IV 估计值'); x.axvline(q.iv.median(), color=sp.ORANGE, lw=1.4)
    print(p, q.iv.median(), q.ols.median(), out)
fig.tight_layout(); sp.save(fig, 'figures/sup/S16-weak'); plt.close(fig)
# ---- 图 4：断点回归 ----
r = pd.read_csv('code/data/S16_rdd.csv'); fig, ax = plt.subplots(figsize=(5.2, 2.7)); 
for g, c, l in [(0, sp.BLUE, '未治疗'), (1, sp.VERMILLION, '治疗')]:
    q = r[r.A == g]; ax.plot(q.L, q.Y, '.', color=c, ms=2.5, alpha=0.35); s = q[abs(q.L - 65) < 3]; k = np.polyfit(s.L, s.Y, 1); xx = np.array([62, 65]) if g == 0 else np.array([65, 68]); ax.plot(xx, np.polyval(k, xx), color=c, lw=2.4, label=l); xf = np.array([65, 75]) if g == 0 else np.array([55, 65]); ax.plot(xf, 92 + 3 * g - 0.25 * (xf - 65), color=c, lw=1, ls='--')
ax.axvline(65, color=sp.INK, lw=0.8, ls=':'); ax.axvspan(62, 68, color='#eeeeee', zorder=0); ax.set_xlabel('年龄 $L$（岁）'); ax.set_ylabel('血氧饱和度（%）'); ax.set_ylim(84, 101); ax.legend(loc='lower left', fontsize=7.5)
sp.save(fig, 'figures/sup/S16-rdd'); plt.close(fig)
