"""第 23 章的补充图（在卷目录下运行：python3 code/supfig_S23.py；先运行 code/S23_separable.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

d = pd.read_csv('code/data/S23_separable.csv')
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.6, 2.75), gridspec_kw={'width_ratios': [1, 1.55]})

# 左：情形 1 中总效应的分解
r = d.iloc[0]
vals = [r['E[Y^(a=0)]'], r['E[Y^(n=0,o=1)]'], r['E[Y^(a=1)]']]
labs = ['戒烟\n$n=0,o=0$', '无尼古丁香烟\n$n=0,o=1$', '继续吸烟\n$n=1,o=1$']
ax1.bar(range(3), [100 * v for v in vals], color=[sp.CONTEXT, sp.SKY, sp.BLUE], width=0.6)
for i, v in enumerate(vals):
    ax1.text(i, 100 * v + 0.6, f'{100 * v:.1f}', ha='center', fontsize=7)
def bracket(ax, x, y0, y1, text, ytext=None):
    ax.annotate('', xy=(x, 100 * y1), xytext=(x, 100 * y0), arrowprops=dict(arrowstyle='<->', lw=0.8, color=sp.INK))
    ax.text(x - 0.08, 100 * (y0 + y1) / 2 if ytext is None else ytext, text, fontsize=6.8, va='center', ha='right')
bracket(ax1, 0.5, vals[0], vals[1], 'O 的效应\n= 纯直接效应')
bracket(ax1, 1.5, vals[1], vals[2], 'N 的效应\n= 总间接效应', ytext=34.5)
ax1.set_xticks(range(3)); ax1.set_xticklabels(labs, fontsize=6.8)
ax1.set_ylabel('1 年心肌梗死风险（%）'); ax1.set_ylim(0, 40)
ax1.set_title('情形 1：总效应的分解', fontsize=8.5)

# 右：四种情形下三个量的比较
names = ['1 故事成立', '2 U 只在 (0,1) 下起作用', '3 O → M', '4 N → Y']
cols = [('中介公式', '中介公式（两臂试验）', sp.VERMILLION, 'o'),
        ('三臂试验第三臂', '三臂试验第三臂', sp.BLUE, 's'),
        ('跨世界真值', r'$\mathrm{E}[Y^{a=1,M^{a=0}}]$', sp.GREEN, 'D')]
for j, (c, lab, col, mk) in enumerate(cols):
    ax2.scatter(100 * d[c], [3 - i + (j - 1) * 0.16 for i in range(4)], color=col, marker=mk, s=16, label=lab, zorder=3)
ax2.set_yticks([3, 2, 1, 0]); ax2.set_yticklabels(names, fontsize=7)
ax2.set_xlabel('风险（%）'); ax2.set_xlim(22, 41); ax2.set_ylim(-0.6, 3.6)
ax2.grid(axis='x', lw=0.4, color=sp.GRID); ax2.set_axisbelow(True)
ax2.legend(frameon=False, fontsize=6.5, loc='upper right')
ax2.set_title('中介公式何时等于无尼古丁香烟的效果', fontsize=8.5)
fig.tight_layout()
sp.save(fig, 'figures/sup/S23-separable')
