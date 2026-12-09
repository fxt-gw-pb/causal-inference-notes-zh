"""C01 的补充图（在卷目录下运行：python3 code/supfig_C01.py；先运行 code/C01_check.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C01_kidney.csv')
fig, ax = plt.subplots(figsize=(4.8, 3.0))
n_small = d.loc[d.X == 'small', 'n'].sum(); w = n_small / d['n'].sum()
for z, col, lab in [(1, sp.BLUE, '处理 1：开放手术'), (0, sp.VERMILLION, '处理 0：小穿刺手术')]:
    s = d[(d.Z == z) & (d.X == 'small')].iloc[0]; l = d[(d.Z == z) & (d.X == 'large')].iloc[0]
    rs, rl = s.succ / s.n, l.succ / l.n
    ax.plot([0, 1], [rl, rs], color=col, lw=1.6, label=lab)
    ax.scatter([0, 1], [rl, rs], s=16, color=col, zorder=3)
    p = s.n / (s.n + l.n); m = rl + p * (rs - rl)
    ax.scatter([p], [m], s=46, color=col, edgecolor='white', lw=0.8, zorder=4)
    ax.plot([p, p], [0.66, m], color=col, lw=0.7, ls=':')
    ax.annotate(f'全组 {m:.0%}', xy=(p, m), xytext=(p + (-0.04 if z == 1 else 0.03), m + (0.02 if z == 1 else -0.035)),
                ha='right' if z == 1 else 'left', fontsize=7, color=col)
    ax.text(p, 0.663, f'{p:.2f}', ha='center', va='bottom', fontsize=6.6, color=col)
    sm = rl + w * (rs - rl)
    ax.scatter([w], [sm], s=40, facecolors='none', edgecolors=col, lw=1.1, zorder=4)
ax.axvline(w, color=sp.CONTEXT, lw=0.7, ls='--')
ax.text(w + 0.01, 0.955, f'全部患者中小结石占 {w:.2f}\n（空心圆：标准化的成功率）', fontsize=6.6, color=sp.INK2, va='top')
ax.set_xlim(-0.03, 1.03); ax.set_ylim(0.66, 0.96)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(['0\n（全是大结石）', '0.25', '0.5', '0.75', '1\n（全是小结石）'])
ax.set_xlabel('组内小结石患者所占比例'); ax.set_ylabel('成功率')
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f'{v:.0%}'))
ax.grid(lw=0.4, color=sp.GRID); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=7, loc='upper left')
fig.tight_layout()
sp.save(fig, 'figures/sup/C01-simpson')
