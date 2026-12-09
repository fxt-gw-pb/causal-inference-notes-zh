"""第 12 章的补充图（在卷目录下运行：先 Rscript code/S12_ipw.R，再 python3 code/supfig_S12.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
d = pd.read_csv('code/data/S12_weights.csv'); T = d.qsmk == 1

# ---- 图 1：加权前后的倾向评分分布（镜像直方图） ----
fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.7), sharey=True, sharex=True, gridspec_kw={'wspace': 0.08})
bins = np.arange(0, 0.82, 0.025)
for ax, wt, t in [(axes[0], np.ones(len(d)), '研究总体（1566 人）'), (axes[1], d.w.values, '伪总体（$W^A$ 加权）')]:
    h1, _ = np.histogram(d.ps[T], bins, weights=wt[T]); h0, _ = np.histogram(d.ps[~T], bins, weights=wt[~T])
    c = (bins[:-1] + bins[1:]) / 2
    ax.bar(c, h1, 0.023, color=sp.VERMILLION, label='戒烟 $A=1$'); ax.bar(c, -h0, 0.023, color=sp.BLUE, label='未戒烟 $A=0$')
    ax.axhline(0, color=sp.INK, lw=0.6); ax.set_title(t); ax.set_xlabel(r'$\hat{\Pr}[A=1|L]$')
    ax.text(0.79, 0.93, f'{wt[T].sum():.0f} 人', transform=ax.transAxes, color=sp.VERMILLION, fontsize=8)
    ax.text(0.79, 0.04, f'{wt[~T].sum():.0f} 人', transform=ax.transAxes, color=sp.BLUE, fontsize=8)
    ax.set_xlim(0, 0.8)
M = 270; axes[0].set_ylim(-M, M); axes[0].set_yticks([-200, -100, 0, 100, 200], ['200', '100', '0', '100', '200']); axes[0].set_ylabel('人数')
axes[0].legend(loc='upper left', fontsize=7, bbox_to_anchor=(0.4, 0.92))
sp.save(fig, 'figures/sup/S12-pseudo'); plt.close(fig)

# ---- 图 2：标准化均数差 ----
s = pd.read_csv('code/data/S12_smd.csv')
name = {'sex': '女性', 'race': '非白人', 'age': '年龄', 'edu1': '教育：8 年级及以下', 'edu2': '教育：高中肄业', 'edu3': '教育：高中', 'edu4': '教育：大学肄业', 'edu5': '教育：大学及以上',
        'smokeintensity': '每日吸烟支数', 'smokeyrs': '吸烟年数', 'ex0': '锻炼：多', 'ex1': '锻炼：中', 'ex2': '锻炼：少', 'act0': '日常活动：很活跃', 'act1': '日常活动：中等', 'act2': '日常活动：不活跃', 'wt71': '基线体重'}
s = s.reindex(s.raw.abs().sort_values().index)
fig, ax = plt.subplots(figsize=(5.0, 3.5)); y = np.arange(len(s))
ax.hlines(y, s.raw, s.ipw, color=sp.LIGHT, lw=1); ax.plot(s.raw, y, 'o', ms=5, mfc='white', mec=sp.INK2, label='加权前'); ax.plot(s.ipw, y, 'o', ms=5, color=sp.BLUE, label='加权后（$W^A$）')
ax.axvline(0, color=sp.INK, lw=0.8)
for v in (-.1, .1): ax.axvline(v, color=sp.CONTEXT, lw=0.8, ls='--')
ax.set_yticks(y, [name[v] for v in s['var']]); ax.set_xlabel('标准化均数差（戒烟组减未戒烟组）'); ax.grid(axis='x', visible=False); ax.legend(loc='lower right', fontsize=7.5)
sp.save(fig, 'figures/sup/S12-love'); plt.close(fig)

# ---- 图 3：两种权重的分布 ----
fig, axes = plt.subplots(2, 2, figsize=(6.6, 3.0), sharex='col', gridspec_kw={'hspace': 0.15, 'wspace': 0.18})
for j, (k, t, mx) in enumerate([('w', '非稳定化权重 $W^A$', 17), ('sw', '稳定化权重 $SW^A$', 4.5)]):
    b = np.linspace(0, mx, 60)
    for i, (g, c, l) in enumerate([(T, sp.VERMILLION, '戒烟'), (~T, sp.BLUE, '未戒烟')]):
        ax = axes[i, j]; ax.hist(d[k][g], b, color=c); v = d[k][g]
        ax.axvline(v.mean(), color=sp.INK, lw=0.9, ls='--')
        ax.text(0.97, 0.9, f'{l}：均值 {v.mean():.2f}，最大 {v.max():.2f}', transform=ax.transAxes, ha='right', va='top', fontsize=7.5)
        if j == 0: ax.set_ylabel('人数')
    axes[0, j].set_title(t); axes[1, j].set_xlabel('权重')
sp.save(fig, 'figures/sup/S12-weights'); plt.close(fig)

# ---- 图 4：连续治疗的边际结构模型 ----
c = pd.read_csv('code/data/S12_dose.csv'); r = pd.read_csv('code/data/S12_cont.csv')
fig, axes = plt.subplots(2, 1, figsize=(4.9, 3.5), sharex=True, gridspec_kw={'height_ratios': [3, 1], 'hspace': 0.1})
ax = axes[0]; ax.fill_between(c.a, c.lo, c.hi, color=sp.BLUE, alpha=0.18, lw=0); ax.plot(c.a, c.e, color=sp.BLUE, label='边际结构模型（加权）'); ax.plot(c.a, c.un, color=sp.INK2, ls='--', lw=1.1, label='不加权的回归')
for a in (0, 20):
    q = c[c.a == a].iloc[0]; ax.plot(a, q.e, 'o', color=sp.VERMILLION, ms=5, zorder=4); ax.annotate(f'{q.e:.1f} kg', (a, q.e), (a + 0.6, q.e - 1.9 if a else q.e + 1.2), fontsize=8, color=sp.VERMILLION)
ax.set_ylabel(r'$\hat{\mathrm{E}}[Y^a]$（kg）'); ax.legend(fontsize=7, loc='upper right'); ax.set_ylim(-4, 12)
axes[1].hist(r.a, np.arange(-30, 41, 2), color=sp.LIGHT); axes[1].set_ylabel('人数'); axes[1].set_xlabel('每日吸烟支数的变化 $a$'); axes[1].set_xlim(-27, 40)
print(r.a.describe(), (r.a >= 20).sum(), (r.a <= -25).sum())
sp.save(fig, 'figures/sup/S12-dose'); plt.close(fig)
