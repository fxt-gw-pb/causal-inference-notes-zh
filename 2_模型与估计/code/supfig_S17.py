"""第 17 章的补充图（在卷目录下运行：先 Rscript code/S17_surv.R，再 python3 code/supfig_S17.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()
c = pd.read_csv('code/data/S17_curves.csv'); h = pd.read_csv('code/data/S17_hazard.csv')
# ---- 图 1：危险率与风险 ----
fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.5))
for q, cl, l, k in [(1, sp.VERMILLION, '戒烟', 'km1'), (0, sp.BLUE, '未戒烟', 'km0')]:
    x = h[h.qsmk == q]; a.plot(x.yr, 1000 * x.d / x.n, 'o-', color=cl, ms=3.5, lw=1.2, label=l); b.step(np.r_[0, c.k], np.r_[0, 100 * (1 - c[k])], where='post', color=cl, label=l)
a.set_xlabel('随访第几年'); a.set_ylabel('每月危险率（‰）'); a.set_xticks(range(1, 11)); a.set_ylim(0, 3.6); a.set_title('危险率', fontsize=9); b.set_xlabel('随访月数'); b.set_ylabel('累计风险（%）'); b.set_title('风险', fontsize=9); b.set_xticks(range(0, 121, 24)); b.legend(fontsize=7.5); b.set_ylim(0, 26)
fig.tight_layout(); sp.save(fig, 'figures/sup/S17-risk'); plt.close(fig)
# ---- 图 2：危险率比的内在选择偏倚 ----
K = 24; p = 0.3; hh = {0: (0.10, 0.01), 1: (0.30, 0.01)}; k = np.arange(1, K + 1); S = {}; hz = {}; sh = {}
for g, (u, v) in hh.items():
    su, sv = (1 - u) ** (k - 1), (1 - v) ** (k - 1); alive = p * su + (1 - p) * sv; hz[g] = (p * su * u + (1 - p) * sv * v) / alive; sh[g] = p * su / alive; S[g] = p * (1 - u) ** k + (1 - p) * (1 - v) ** k
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.3))
for g, cl, l in [(1, sp.VERMILLION, '治疗'), (0, sp.BLUE, '未治疗')]:
    ax[0].plot(np.r_[0, k], np.r_[1, S[g]], color=cl, label=l); ax[1].plot(k, 100 * sh[g], color=cl)
ax[2].plot(k, hz[1] / hz[0], color=sp.INK); ax[2].axhline(1, color=sp.INK, ls='--', lw=0.8); ax[2].fill_between(k, hz[1] / hz[0], 1, where=hz[1] / hz[0] < 1, color=sp.ORANGE, alpha=0.4, lw=0)
ax[0].set_ylim(0.4, 1); ax[0].legend(fontsize=7.5); ax[0].set_title('生存概率', fontsize=9); ax[1].set_title('存活者中高危者的比例（%）', fontsize=9); ax[2].set_title('危险率比', fontsize=9); ax[1].set_ylim(0, 32); ax[2].set_ylim(0, 3)
for x in ax: x.set_xlabel('月'); x.set_xticks(range(0, 25, 6))
fig.tight_layout(); sp.save(fig, 'figures/sup/S17-hr'); plt.close(fig); r = hz[1] / hz[0]; print('HR', r.round(2)[[0, 2, 4, 5, 6, 8, 11, 17, 23]], '首次<1', k[r < 1][0], '最低', r.min(), k[r.argmin()], 'S24', S[1][-1], S[0][-1], 'share6', sh[1][5], sh[0][5])
# ---- 图 3：调整前后 ----
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.4))
for x, (z0, z1, t) in zip(ax, [('km0', 'km1', '未调整'), ('ip0', 'ip1', 'IP 加权')]):
    x.plot(np.r_[0, c.k], np.r_[1, c[z1]] * 100, color=sp.VERMILLION, label='戒烟'); x.plot(np.r_[0, c.k], np.r_[1, c[z0]] * 100, color=sp.BLUE, label='未戒烟'); x.set_ylim(74, 100.5); x.set_title(t, fontsize=9); x.set_ylabel('生存概率（%）')
ax[0].legend(fontsize=7.5, loc='lower left')
x = ax[2]; x.plot(c.k, 100 * (c.ip1 - c.ip0), color=sp.INK, label='IP 加权'); x.fill_between(c.k, 100 * c.lo2, 100 * c.hi2, color=sp.SKY, alpha=0.35, lw=0); x.plot(c.k, 100 * (c.g1 - c.g0), color=sp.GREEN, ls='--', label='参数 g 公式'); x.plot(c.k, 100 * (c.km1 - c.km0), color=sp.VERMILLION, lw=0.9, label='未调整'); x.axhline(0, color=sp.INK, lw=0.6); x.set_title('生存概率之差（百分点）', fontsize=9); x.legend(fontsize=7, loc='lower left'); x.set_ylim(-11, 5)
for x in ax: x.set_xlabel('随访月数'); x.set_xticks(range(0, 121, 24))
fig.tight_layout(); sp.save(fig, 'figures/sup/S17-curves'); plt.close(fig)
# ---- 图 4：人为删失 ----
fig, ax = plt.subplots(figsize=(5.6, 2.6)); y = 0; yt, yl = [], []
for t, (t0, t1) in zip((1, 2, 3), ((36, 24), (72, 48), (108, 72))):
    for lab, T, cl in (('未治疗', t0, sp.BLUE), ('治疗', t1, sp.VERMILLION)):
        ax.plot([0, min(T, 60)], [y, y], color=cl, lw=4, solid_capstyle='butt'); 
        if T > 60: ax.plot([60, T], [y, y], color=cl, lw=2, ls=(0, (1.5, 1.5)), alpha=0.6)
        ax.plot(T, y, 'X' if T <= 60 else 'o', color=cl if T <= 60 else 'white', mec=cl, ms=7); ax.text(T + 3, y, f'{T}', va='center', fontsize=8); yt.append(y); yl.append(f'类型 {t}，{lab}'); y -= 1
    ax.text(122, y + 1.5, ['两种情况下都观察到：保留', '只有治疗时观察到：剔除', '都观察不到：剔除'][t - 1], va='center', fontsize=8, color=sp.GREEN if t == 1 else sp.INK); y -= 0.5
ax.axvline(60, color=sp.INK, lw=1, ls='--'); ax.text(60, 0.75, '随访结束', ha='center', fontsize=8); ax.set_yticks(yt, yl); ax.set_xlim(0, 120); ax.set_xticks(range(0, 121, 12)); ax.set_ylim(y, 1.3); ax.set_xlabel('月'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/S17-artcens'); plt.close(fig)
