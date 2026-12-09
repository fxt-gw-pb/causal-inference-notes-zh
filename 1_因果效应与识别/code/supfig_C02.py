"""C02 的补充图（在卷目录下运行：python3 code/supfig_C02.py；先运行 code/C02_frt_lalonde.R）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
import sci_palette as sp
sp.apply(); plt.rcParams['axes.unicode_minus'] = False

d = pd.read_csv('code/data/C02_perm_diff.csv')['diff'].to_numpy()
s = pd.read_csv('code/data/C02_lalonde_summary.csv').iloc[0]
fig, ax = plt.subplots(figsize=(4.8, 2.8))
ax.hist(d, bins=60, density=True, color=sp.LIGHT, edgecolor='white', lw=0.3, label='FRT：置换 $10^4$ 次的随机化分布')
x = np.linspace(-2800, 2800, 400)
ax.plot(x, norm.pdf(x, 0, s.sd_frt), color=sp.BLUE, lw=1.4, label=f'正态近似，合并方差（标准差 {s.sd_frt:.0f}）')
ax.plot(x, norm.pdf(x, 0, s.se_neyman), color=sp.ORANGE, lw=1.4, ls='--', label=f'Neyman 正态近似（标准误 {s.se_neyman:.0f}）')
ax.axvline(s.obs, color=sp.INK, lw=1.0)
ax.text(s.obs + 60, ax.get_ylim()[1] * 0.92, f'观测值\n{s.obs:.0f}', fontsize=7, color=sp.INK, va='top')
ax.set_xlabel('均值差（美元）'); ax.set_ylabel('密度')
ax.set_yticks([])
ax.set_xlim(-2800, 2800)
ax.legend(frameon=False, fontsize=6.8, loc='upper left')
fig.tight_layout()
sp.save(fig, 'figures/sup/C02-frt-neyman')
