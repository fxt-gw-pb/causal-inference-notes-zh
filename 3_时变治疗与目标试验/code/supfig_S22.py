"""第 22 章的补充图（在卷目录下运行：python3 code/supfig_S22.py；先运行 code/S22_clone_censor.R）。"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/S22_curves.csv')
d = pd.concat([pd.DataFrame({c: [0.0] for c in d.columns}), d], ignore_index=True)  # 时间零点风险为 0
fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.5), sharey=True)
for ax, (c1, c0, title) in zip(axes, [('err1_1', 'err1_0', '错误 1：按是否“曾经治疗”分组'),
                                     ('err2_1', 'err2_0', '错误 2：按宽限期内是否开始分组'),
                                     ('ccw_1', 'ccw_0', '克隆–删失–加权')]):
    ax.plot(d.month, 100 * d.true_1, color=sp.BLUE, lw=0.9, ls='--')
    ax.plot(d.month, 100 * d.true_0, color=sp.VERMILLION, lw=0.9, ls='--')
    ax.plot(d.month, 100 * d[c1], color=sp.BLUE, lw=1.6, label='宽限期内开始治疗')
    ax.plot(d.month, 100 * d[c0], color=sp.VERMILLION, lw=1.6, label='从不治疗')
    ax.set_title(title, fontsize=7.8)
    ax.set_xlabel('月'); ax.set_xlim(0, 24); ax.set_xticks([0, 6, 12, 18, 24])
axes[0].set_ylabel('累积死亡风险（%）')
axes[0].legend(frameon=False, fontsize=6.8, loc='upper left')
axes[2].text(23.5, 100 * d.true_0.iloc[-1] + 1.5, '虚线：真值', ha='right', fontsize=7, color=sp.INK)
sp.save(fig, 'figures/sup/S22-ccw')
