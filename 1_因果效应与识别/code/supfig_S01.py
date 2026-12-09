"""第 1 章的补充图（在卷目录下运行：python3 code/supfig_S01.py）。"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
import sci_palette as sp
sp.apply()

god = "瑞亚 克洛诺斯 得墨忒耳 哈得斯 赫斯提亚 波塞冬 赫拉 宙斯 阿耳忒弥斯 阿波罗 勒托 阿瑞斯 雅典娜 赫淮斯托斯 阿佛洛狄忒 波吕斐摩斯 珀耳塞福涅 赫耳墨斯 赫柏 狄俄尼索斯".split()
Y0 = np.array([0,1,0,0,0,1,0,0,1,1,0,1,1,0,0,0,1,1,1,1])
Y1 = np.array([1,0,0,0,0,0,0,1,1,0,1,1,1,1,1,1,1,0,0,0])
A = np.array([0,0,0,0,1,1,1,1,0,0,0,1,1,1,1,1,1,1,1,1])
DEAD, ALIVE, HID = sp.VERMILLION, sp.SKY, '#EFEEEA'

# ---- 图 1：两个世界（上）与我们看到的（下） ----
eff = Y1 - Y0
grp = [np.where((eff == -1))[0], np.where((eff == 1))[0], np.where((eff == 0) & (Y0 == 0))[0], np.where((eff == 0) & (Y0 == 1))[0]]
lab = ['移植有益（6 人）', '移植有害（6 人）', '均存活（4 人）', '均死亡（4 人）']
order = np.concatenate(grp)
fig, axes = plt.subplots(2, 1, figsize=(6.6, 3.5), gridspec_kw={'hspace': 0.32})
for k, ax in enumerate(axes):
    x0 = 0; xt = []; 
    for g, l in zip(grp, lab):
        for j, i in enumerate(g):
            x = x0 + j; xt.append(x)
            for row, (y, a) in enumerate([(Y0[i], 0), (Y1[i], 1)]):
                seen = (k == 0) or (A[i] == a)
                ax.add_patch(Rectangle((x, 1 - row), 0.9, 0.86, facecolor=(DEAD if y else ALIVE) if seen else HID, edgecolor='none'))
                ax.text(x + 0.45, 1 - row + 0.43, (str(y) if seen else '?'), ha='center', va='center', fontsize=7.5,
                        color=('white' if y else sp.INK) if seen else sp.CONTEXT)
        if k == 0:
            ax.text(x0 + len(g) / 2 - 0.05, 2.08, l, ha='center', va='bottom', fontsize=7.5)
        x0 += len(g) + 0.5
    ax.set_xlim(-0.1, x0 - 0.4); ax.set_ylim(0, 2.05); ax.grid(False)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_yticks([1.43, 0.43], ['不移植 $Y^{a=0}$', '移植 $Y^{a=1}$']); ax.tick_params(length=0)
    if k == 1:
        ax.set_xticks([x + 0.45 for x in xt], ['\n'.join(god[i]) for i in order], fontsize=6, linespacing=1.0)
        ax.set_title('实际可观测的数据（表 1.2）', loc='left', fontsize=8)
    else:
        ax.set_xticks([]); ax.set_title('全部反事实结局（表 1.1）', loc='left', fontsize=8, pad=17)
axes[1].legend(handles=[Patch(color=DEAD, label='1 死亡'), Patch(color=ALIVE, label='0 存活'), Patch(color=HID, label='? 不可观测')],
               loc='upper right', bbox_to_anchor=(1.0, 1.27), ncol=3, fontsize=7, handlelength=1, columnspacing=1.2)
sp.save(fig, 'figures/sup/S01-two-worlds'); plt.close(fig)

# ---- 图 2：因果是沿着线比，关联是跨着线比 ----
fig, ax = plt.subplots(figsize=(4.6, 2.9))
p1, p0 = 7 / 13, 3 / 7
for p, c, l, obs in [(p1, sp.VERMILLION, '实际移植的 13 人', 1), (p0, sp.BLUE, '实际未移植的 7 人', 0)]:
    ax.plot([0, 1], [p, p], color=c, lw=1.6)
    for x in (0, 1):
        ax.plot(x, p, 'o', ms=8, mfc=c if x == obs else 'white', mec=c, mew=1.6, zorder=3)
    ax.text(0.5, p + (0.012 if obs else -0.012), l, color=c, ha='center', va='bottom' if obs else 'top', fontsize=8)
ax.plot([0, 1], [.5, .5], color=sp.INK2, lw=1, ls='--'); ax.text(0.5, 0.503, '全部 20 人：0.50', color=sp.INK2, ha='center', va='bottom', fontsize=7.5)
ax.annotate('', xy=(1.16, p1), xytext=(1.16, p0), arrowprops=dict(arrowstyle='<->', color=sp.INK, lw=0.9))
ax.text(1.19, (p1 + p0) / 2, '关联：\n$7/13 - 3/7$\n$= 0.11$', va='center', fontsize=8)
ax.text(1.04, p1 + .012, '7/13', fontsize=7.5, color=sp.VERMILLION); ax.text(-0.04, p0 - .026, '3/7', fontsize=7.5, color=sp.BLUE, ha='right')
ax.set_xlim(-0.22, 1.5); ax.set_ylim(0.36, 0.62); ax.set_xticks([0, 1], ['假如都不移植\n$a=0$', '假如都移植\n$a=1$']); ax.grid(axis='x', visible=False)
ax.set_ylabel('死亡风险'); ax.plot([], [], 'o', mfc=sp.INK2, mec=sp.INK2, label='可观测'); ax.plot([], [], 'o', mfc='white', mec=sp.INK2, label='不可观测（反事实）')
ax.legend(loc='lower right', fontsize=7, bbox_to_anchor=(1.0, 0.0))
sp.save(fig, 'figures/sup/S01-cause-assoc'); plt.close(fig)

# ---- 图 3：同一个效应，三把尺子 ----
fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.2), gridspec_kw={'wspace': 0.42})
r = np.linspace(0.002, 0.48, 300); R = 2 * r
axes[0].plot(r, R / r, color=sp.BLUE); axes[0].set_ylim(0, 5); axes[0].set_title('风险比')
axes[1].plot(r, R - r, color=sp.VERMILLION); axes[1].set_ylim(0, 0.5); axes[1].set_title('风险差')
axes[2].plot(r, (R / (1 - R)) / (r / (1 - r)), color=sp.GREEN); axes[2].axhline(2, color=sp.CONTEXT, lw=0.8, ls='--'); axes[2].set_ylim(0, 20)
axes[2].text(0.49, 1.6, '风险比 = 2', fontsize=7, color=sp.INK2, ha='right', va='top'); axes[2].set_title('比值比')
for a in axes: a.set_xlabel('不治疗时的风险'); a.set_xlim(0, 0.5)
sp.save(fig, 'figures/sup/S01-scales'); plt.close(fig)

# ---- 图 4：样本越大，样本比例越靠近 0.57 ----
rng = np.random.default_rng(1)
fig, ax = plt.subplots(figsize=(5.2, 2.4))
for k, n in enumerate([20, 200, 2000]):
    ph = rng.binomial(n, 0.57, 300) / n
    ax.scatter(ph, k + rng.uniform(-0.28, 0.28, 300), s=5, color=sp.BLUE, alpha=0.45, lw=0)
ax.axvline(0.57, color=sp.INK, lw=1); ax.text(0.574, 2.52, '超总体概率 0.57', fontsize=7.5, va='bottom')
ax.plot(0.5, 0, 'D', color=sp.VERMILLION, ms=6, zorder=4); ax.annotate('正文中的样本：10/20 = 0.50', (0.5, 0), (0.22, 0.75), fontsize=7.5, color=sp.VERMILLION, arrowprops=dict(arrowstyle='-', color=sp.VERMILLION, lw=0.7))
ax.set_yticks([0, 1, 2], ['$n=20$', '$n=200$', '$n=2000$']); ax.set_ylim(-0.5, 2.9); ax.set_xlim(0.18, 0.95); ax.set_xlabel('样本中的死亡比例（不移植时）'); ax.grid(axis='y', visible=False)
sp.save(fig, 'figures/sup/S01-sampling'); plt.close(fig)
