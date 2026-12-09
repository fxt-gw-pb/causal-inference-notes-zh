"""B1 的补充图：共用模拟数据在各策略下的真值（在卷目录下运行：python3 code/supfig_B1.py）。"""
import sys; sys.path.insert(0, 'scripts')
import csv
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

rows = list(csv.DictReader(open('code/data/B1_truth.csv', encoding='utf-8')))
def series(sc, st, col):
    r = [x for x in rows if x['scenario'] == sc and x['strategy'] == st]
    return [0] + [int(x['K']) for x in r], ([0.0] if col != 'meanY' else [None]) + [float(x[col]) for x in r]

lab = {'always': '一直用药', 'never': '一直不用药', 'dynamic': '出现 $L_k=1$ 时开始用药', 'grace': '宽限期 3 个时段内开始用药', 'natural': '自然过程（不干预）'}
col = {'always': sp.BLUE, 'never': sp.VERMILLION, 'dynamic': sp.GREEN, 'grace': sp.ORANGE, 'natural': sp.CONTEXT}
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.6), gridspec_kw={'wspace': 0.32})
for st in ['always', 'never', 'dynamic', 'grace', 'natural']:
    x, y = series('effect', st, 'risk_nocomp')
    axes[0].plot(x, y, color=col[st], ls='--' if st == 'natural' else '-', label=lab[st])
    x, y = series('effect', st, 'meanY')
    axes[1].plot(x[1:], y[1:], color=col[st], ls='--' if st == 'natural' else '-')
x, y = series('null', 'always', 'risk_nocomp')
axes[0].plot(x, y, color=sp.INK, lw=0.8, ls=':', label='g 零情形：所有策略')
axes[0].set_title('生存结局：累积风险 $\\Pr[Y_K^g=1]$', loc='left')
axes[0].set_xlabel('随访时段数 $K$'); axes[0].set_ylim(0, 0.6); axes[0].set_xlim(0, 12)
axes[1].set_title('连续结局：$\\mathrm{E}[Y^g]$（随访 $K$ 个时段）', loc='left')
axes[1].set_xlabel('随访时段数 $K$'); axes[1].set_xlim(1, 12)
axes[1].axhline(20.5, color=sp.INK, lw=0.8, ls=':')
for ax in axes: ax.set_xticks([1, 2, 4, 6, 8, 10, 12])
axes[0].legend(loc='upper left', fontsize=6.5, handlelength=1.8)
sp.save(fig, 'figures/sup/B1-truth')
