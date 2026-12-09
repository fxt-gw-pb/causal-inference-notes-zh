"""配套 C07（Ding 第 13、15 章）的补充图（卷目录下运行：先 Rscript code/C07_att.R，再 python3 code/supfig_C07.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
# ---- 图 1：权重函数 ----
e = np.linspace(0.02, 0.98, 300); H = [('全部（$\\tau$）', 1 + 0 * e, sp.INK, '-'), ('处理组（$\\tau_T$）', e, sp.VERMILLION, '-'), ('对照组（$\\tau_C$）', 1 - e, sp.BLUE, '-'), ('重叠总体（$\\tau_O$）', e * (1 - e), sp.GREEN, '--')]
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.3))
for l, h, c, s in H:
    ax[0].plot(e, h, color=c, ls=s, label=l); ax[1].plot(e, h / e, color=c, ls=s); ax[2].plot(e, h / (1 - e), color=c, ls=s)
ax[0].set_title('$h(X)$：对总体的加权', fontsize=8.7); ax[1].set_title('处理组个体的权重', fontsize=8.7); ax[2].set_title('对照组个体的权重', fontsize=8.7); ax[0].set_ylim(0, 1.85); ax[1].set_ylim(0, 6); ax[2].set_ylim(0, 6); ax[0].legend(fontsize=6.8, loc='upper center', ncol=2)
for a in ax: a.set_xlabel('倾向评分 $e(X)$')
fig.tight_layout(); sp.save(fig, 'figures/sup/C07-weights'); plt.close(fig)
# ---- 图 2：LaLonde 数据 ----
t = pd.read_csv('code/data/C07_love.csv'); N = dict(age='年龄', educ='受教育年数', black='黑人', hisp='西班牙裔', marr='已婚', nodegree='无高中文凭', re74='1974 年收入', re75='1975 年收入', u74='1974 年失业', u75='1975 年失业'); y = np.arange(len(t), 0, -1)
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.7), gridspec_kw=dict(width_ratios=[1.1, 1]))
a.plot(t.before, y, 'o', mfc='white', mec=sp.INK, ms=5.5, label='匹配前'); a.plot(t.after, y, 'o', color=sp.BLUE, ms=5.5, label='匹配后'); a.axvspan(-0.1, 0.1, color='#e8e8e8', zorder=0); a.set_yticks(y, [N[v] for v in t.v]); a.set_xlabel('标准化差值'); a.legend(fontsize=7.5, loc='lower left'); a.grid(axis='y', visible=False)
R = [('试验：均值之差', 1794, 671, sp.GREEN), ('观察性：均值之差', -8498, 583, sp.VERMILLION), ('观察性：回归', 1066, 628, sp.VERMILLION), ('观察性：含交互项的回归', -4259, 3211, sp.VERMILLION), ('观察性：1:1 匹配', 1796, 910, sp.BLUE)]; yy = np.arange(5, 0, -1)
for q, (l, m, s, c) in zip(yy, R): b.plot([(m - 1.96 * s) / 1000, (m + 1.96 * s) / 1000], [q, q], color=c, lw=1.6); b.plot(m / 1000, q, 's', color=c, ms=5)
b.axvline(0, color=sp.INK, lw=0.8); b.axvline(1.794, color=sp.GREEN, lw=0.8, ls=':'); b.set_yticks(yy, [r[0] for r in R]); b.set_xlabel('培训对收入的效应（千美元）'); b.grid(axis='y', visible=False); b.set_ylim(0.5, 5.5)
fig.tight_layout(); sp.save(fig, 'figures/sup/C07-lalonde'); plt.close(fig)
