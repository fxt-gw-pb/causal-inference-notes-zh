"""第 21 章的补充图（在卷目录下运行：python3 code/supfig_S21.py；先运行 code/S21_gmethods.R）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

# ---- 图 1：各方法估计的“始终用药”与“从不用药”之差 ----
d = pd.read_csv('code/data/S21_estimates.csv').set_index('方法')
truth = d.loc['真值', '差']
rows = [('未调整', '未调整', 'bad'),
        ('参数g公式', '参数 g 公式', 'ok'), ('ICE', 'ICE（迭代条件期望）', 'ok'),
        ('IP加权', 'IP 加权', 'ok'), ('双稳健', '双稳健', 'ok'),
        ('IP加权_治疗模型错', 'IP 加权：治疗模型漏掉 $L_k$', 'bad'),
        ('ICE_结局模型错', 'ICE：结局模型只用当期 $L$', 'bad'),
        ('双稳健_治疗模型错', '双稳健：治疗模型错', 'ok'),
        ('双稳健_结局模型错', '双稳健：结局模型错', 'ok'),
        ('双稳健_两者都错', '双稳健：两个模型都错', 'bad')]
fig, ax = plt.subplots(figsize=(5.6, 3.0))
yy = np.arange(len(rows))[::-1]
for y, (key, lab, kind) in zip(yy, rows):
    v = d.loc[key, '差']
    c = sp.GREEN if kind == 'ok' else sp.VERMILLION
    ax.plot(v, y, 'o', color=c, ms=5)
    ax.text(v + 0.15, y, f'{v:.2f}', va='center', fontsize=6.5)
ax.axvline(truth, color=sp.INK, lw=0.8, ls='--')
ax.text(truth + 0.12, len(rows) - 0.45, f'真值 {truth:.2f}', ha='left', fontsize=6.8)
for yline in (yy[0] - 0.5, yy[4] - 0.5):
    ax.axhline(yline, color=sp.LIGHT, lw=0.6)
ax.set_yticks(yy, [r[1] for r in rows]); ax.set_xlim(1.5, 10.8); ax.set_ylim(-0.7, len(rows) + 0.1)
ax.set_xlabel('“始终用药”与“从不用药”下 $Y$ 的均值之差')
ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/S21-estimates')

# ---- 图 2：非稳定化与稳定化 IP 权重的分布 ----
w = pd.read_csv('code/data/S21_weights.csv')
fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.2), gridspec_kw={'wspace': 0.3})
for ax, col, c, title in ((axes[0], 'W', sp.VERMILLION, '非稳定化权重 $W^{\\bar A}$'),
                          (axes[1], 'SW', sp.BLUE, '稳定化权重 $SW^{\\bar A}$')):
    x = np.log10(w[col])
    ax.hist(x, bins=60, color=c, alpha=0.85)
    ax.axvline(np.log10(w[col].mean()), color=sp.INK, lw=0.8, ls='--')
    ax.set_title(title + f'：均值 {w[col].mean():.2f}，最大 {w[col].max():.0f}', loc='left', fontsize=7.5)
    ticks = np.arange(np.floor(x.min()), np.ceil(x.max()) + 1)
    ax.set_xticks(ticks, [f'{10**t:g}' for t in ticks]); ax.set_yticks([])
    ax.set_xlabel('权重（对数刻度）')
sp.save(fig, 'figures/sup/S21-weights')
