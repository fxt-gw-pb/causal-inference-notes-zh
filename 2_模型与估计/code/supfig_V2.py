"""卷二收尾：方法对照森林图（在卷目录下运行：先 Rscript code/V2_methods.R，再 python3 code/supfig_V2.py）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
R = pd.read_csv('code/data/V2_methods.csv').set_index('k')
rows = [('crude', '未调整的均数差'), ('reg', '结局回归（15.1 节）'), ('gform', '参数 g 公式（第 13 章）'), ('ipw', 'IP 加权（第 12 章）'),
        ('gest', 'g 估计（第 14 章）'), ('ps', '倾向评分标准化（15.3 节）'), ('match', '倾向评分匹配（15.4 节）'), ('dr', '双重稳健（Ding 第 12 章）'), ('iv', '工具变量（第 16 章）')]
fig, ax = plt.subplots(figsize=(6.2, 3.3)); n = len(rows); lo, hi = -0.5, 6.4
for i, (k, l) in enumerate(rows):
    y = n - i; r = R.loc[k]; c = {'crude': sp.INK, 'iv': sp.VERMILLION}.get(k, sp.BLUE)
    ax.hlines(y, max(r.lo, lo), min(r.hi, hi), color=c, lw=1.5); ax.plot(r.est, y, 's', color=c, ms=5)
    if r.lo < lo: ax.plot(lo, y, '<', color=c, ms=5, clip_on=False)
    if r.hi > hi: ax.plot(hi, y, '>', color=c, ms=5, clip_on=False)
    f = lambda v: f'{v:.1f}'.replace('-', '$-$')
    ax.text(hi + 0.25, y, f'{f(r.est)}（{f(r.lo)}，{f(r.hi)}）', va='center', fontsize=8)
ax.axvline(0, color=sp.INK, lw=0.8); ax.set_xlim(lo, hi); ax.set_ylim(0.4, n + 0.6)
ax.set_yticks([n - i for i in range(n)], [l for _, l in rows]); ax.set_xlabel('戒烟对 1971–1982 年体重变化的效应（kg）'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/V2-forest'); plt.close(fig)
