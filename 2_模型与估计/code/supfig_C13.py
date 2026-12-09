"""配套 C13（竞争事件）的补充图（卷目录下运行：先 Rscript code/C13_compete.R，再 python3 code/supfig_C13.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
c = pd.read_csv('code/data/C13_curves.csv'); e = pd.read_csv('code/data/C13_est.csv').set_index('name')
fig, ax = plt.subplots(1, 3, figsize=(6.9, 2.6), sharey=True)
for a, (m, t) in zip(ax, [('total', '前列腺癌死亡\n不消除竞争事件（总效应）'), ('other', '其他原因死亡\n（竞争事件）'), ('direct', '前列腺癌死亡\n消除竞争事件（直接效应）')]):
    for r, col, l in [(0, sp.BLUE, '安慰剂'), (1, sp.VERMILLION, '大剂量雌激素')]:
        q = c[(c.m == m) & (c.rx == r)]; x = np.r_[0, q.k]; a.plot(x, np.r_[0, q.g], color=col, lw=1.6, label=l); a.step(x, np.r_[0, q.ip], where='post', color=col, lw=0.9, alpha=0.6)
    z = e.loc[f'{m}.g.RD']; a.set_title(t, fontsize=8.3); a.text(2, 0.545, f'风险差 {z.est:.2f}（{z.lo:.2f}，{z.hi:.2f}）'.replace('-', '–'), fontsize=7); a.set_xlim(0, 60); a.set_ylim(0, 0.6); a.set_xticks(range(0, 61, 12)); a.set_xlabel('随访月数')
ax[0].set_ylabel('累积风险'); ax[0].legend(fontsize=7.5, frameon=False, loc=(0.02, 0.68)); fig.tight_layout(); sp.save(fig, 'figures/sup/C13-curves'); plt.close(fig)
s = pd.read_csv('code/data/C13_sim.csv', index_col=0); fig, ax = plt.subplots(1, 2, figsize=(6.3, 2.4), gridspec_kw={'width_ratios': [1.15, 1]})
lab = ['总效应', '直接效应（真值）', '直接效应（按独立删失估计）', '竞争事件的总效应']
for i, (k, col, l, off) in enumerate([('独立', sp.BLUE, '竞争事件与目标事件无共同原因', .12), ('共同原因', sp.VERMILLION, '有未测量的共同原因', -.12)]):
    z = s.loc[k]; v = [z.tot1 - z.tot0, z.tru1 - z.tru0, z.km1 - z.km0, z.oth1 - z.oth0]
    ax[0].plot(v, np.arange(3, -1, -1) + off, 'os'[i], ms=5.5, color=col, label=l); ax[1].plot([z.csHR, z.subHR], np.array([1, 0]) + off*.6, 'os'[i], ms=5.5, color=col)
    for q, y in zip(v, np.arange(3, -1, -1) + off): ax[0].text(q + (.015 if q > -.005 else -.015), y, (f'{q:+.2f}' if abs(q) > .005 else '0.00').replace('-', '–'), fontsize=7, va='center', ha='left' if q > -.005 else 'right', color=col)
    for q, y in zip([z.csHR, z.subHR], np.array([1, 0]) + off*.6): ax[1].text(q + .016, y, f'{q:.2f}', fontsize=7, va='center', color=col)
ax[0].axvline(0, color=sp.INK, lw=.9, ls='--'); ax[0].set_yticks([3, 2, 1, 0]); ax[0].set_yticklabels(lab, fontsize=7.5); ax[0].set_xlim(-.12, .34); ax[0].set_ylim(-.5, 3.5); ax[0].set_xlabel('5 年风险差'); h, g = ax[0].get_legend_handles_labels(); ax[0].set_xlim(-.14, .32)
ax[1].axvline(1, color=sp.INK, lw=.9, ls='--'); ax[1].set_yticks([1, 0]); ax[1].set_yticklabels(['特定原因\n危险率比', '部分分布\n危险率比'], fontsize=7.5); ax[1].set_xlim(.68, 1.08); ax[1].set_ylim(-.5, 1.5); ax[1].set_xlabel('危险率比')
fig.tight_layout(rect=(0, 0, 1, .93)); fig.legend(h, g, loc='upper center', ncol=2, frameon=False, fontsize=7.5); sp.save(fig, 'figures/sup/C13-sim'); plt.close(fig)
