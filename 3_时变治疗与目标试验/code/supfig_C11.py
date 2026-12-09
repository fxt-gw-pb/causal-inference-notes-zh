"""C11 的补充图（在卷目录下运行：python3 code/supfig_C11.py；先运行 code/C11_ards_bounds.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C11_ards.csv').iloc[0]
p11, p10, p00 = d['p11'], d['p10'], d['p00']
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.6, 2.45), gridspec_kw={'width_ratios': [1.35, 1]})

# 左：两组的潜在层构成；竖线分开观测到的 M = 1（存活）与 M = 0（死亡）
col = {'(1,1)': sp.BLUE, '(1,0)': sp.ORANGE, '(0,0)': sp.LIGHT}
rows = {1: [('(1,1)', p11), ('(1,0)', p10), ('(0,0)', p00)],   # Z = 1：M(1) = 1 者存活
        0: [('(1,1)', p11), ('(1,0)', p10), ('(0,0)', p00)]}   # Z = 0：只有 (1,1) 存活
cut = {1: p11 + p10, 0: p11}
for y, z in [(1, 1), (0, 0)]:
    left = 0
    for k, w in rows[z]:
        ax1.barh(y, w, left=left, height=0.5, color=col[k], edgecolor='white', lw=0.8,
                 label=k if z == 1 else None)
        left += w
    ax1.plot([cut[z]] * 2, [y - 0.34, y + 0.34], color=sp.INK, lw=1.3)
    ax1.text(cut[z] / 2, y + 0.33, '存活 $M=1$', ha='center', va='bottom', fontsize=6.8, color=sp.INK)
    ax1.text((1 + cut[z]) / 2, y + 0.33, '死亡 $M=0$', ha='center', va='bottom', fontsize=6.8, color=sp.INK2)
ax1.set_yticks([1, 0]); ax1.set_yticklabels(['$Z=1$\n低潮气量', '$Z=0$\n传统潮气量'])
ax1.set_xlim(0, 1); ax1.set_ylim(-0.5, 1.7); ax1.set_xlabel('比例')
ax1.legend(title='主层 $\\{M(1), M(0)\\}$', title_fontsize=6.8, fontsize=6.8, frameon=False,
           ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.45))
ax1.set_title('处理组的存活者混有 (1,0) 层', fontsize=8.5)

# 右：tau(1,1) 的朴素比较、界与 Imbens-Manski 区间
ax2.axvline(0, color=sp.CONTEXT, lw=0.8, ls='--')
ax2.plot([d['im_l'], d['im_u']], [0, 0], color=sp.INK2, lw=1.0)
ax2.plot([d['l'], d['u']], [0, 0], color=sp.BLUE, lw=5, solid_capstyle='butt')
ax2.scatter([d['naive']], [1], s=22, color=sp.VERMILLION, zorder=4)
ax2.set_yticks([1, 0]); ax2.set_yticklabels(['两组存活者\n直接比较', '定理 26.1'])
ax2.set_ylim(-0.6, 1.6); ax2.set_xlim(-0.32, 0.08)
ax2.text((d['l'] + d['u']) / 2, 0.22, '界', ha='center', fontsize=7, color=sp.BLUE)
ax2.text(d['im_l'], -0.32, 'Imbens–Manski 95% 区间', ha='left', fontsize=6.6, color=sp.INK2)
ax2.set_xlabel('存活者平均因果效应 $\\tau(1,1)$')
ax2.grid(axis='x', lw=0.4, color=sp.GRID); ax2.set_axisbelow(True)
ax2.set_title('只能给出界', fontsize=8.5)
fig.tight_layout()
sp.save(fig, 'figures/sup/C11-ards')
