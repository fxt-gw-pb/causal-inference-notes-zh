"""第 19 章的补充图（在卷目录下运行：python3 code/supfig_S19.py）。"""
import sys; sys.path.insert(0, 'scripts')
import matplotlib.pyplot as plt
import sci_palette as sp
sp.apply()

# ---- 图 1：两个时点的治疗策略树（静态 vs 动态） ----
def tree(ax, rule, color, title):
    """rule(a0, l1) -> a1；rule0 为 A0 的取值。各层：根 -> A0 -> L1 -> A1。"""
    a0_chosen, f = rule
    pos = {'root': (0, 0)}
    for a0 in (0, 1):
        pos[(a0,)] = (1, 1.6 if a0 == 0 else -1.6)
        for l1 in (0, 1):
            pos[(a0, l1)] = (2, pos[(a0,)][1] + (0.8 if l1 == 0 else -0.8))
            for a1 in (0, 1):
                pos[(a0, l1, a1)] = (3, pos[(a0, l1)][1] + (0.35 if a1 == 0 else -0.35))
    def edge(p, q, kind):
        (x0, y0), (x1, y1) = pos[p], pos[q]
        if kind == 'off':
            ax.plot([x0, x1], [y0, y1], color=sp.GRID, lw=0.9, zorder=1)
        elif kind == 'nature':
            ax.plot([x0, x1], [y0, y1], color=color, lw=1.0, ls=(0, (3, 2)), zorder=2)
        else:
            ax.plot([x0, x1], [y0, y1], color=color, lw=2.4, zorder=3)
    for a0 in (0, 1):
        on0 = a0 == a0_chosen
        edge('root', (a0,), 'on' if on0 else 'off')
        for l1 in (0, 1):
            edge((a0,), (a0, l1), 'nature' if on0 else 'off')
            for a1 in (0, 1):
                edge((a0, l1), (a0, l1, a1), 'on' if on0 and f(l1) == a1 else 'off')
    def lab(key, text, on):
        x, y = pos[key]
        ax.text(x, y, text, ha='center', va='center', fontsize=6.8, zorder=4,
                color=sp.INK if on else sp.CONTEXT,
                bbox=dict(boxstyle='round,pad=0.18', fc='white', ec=color if on else sp.LIGHT, lw=0.7))
    lab('root', '$L_0=0$', True)
    for a0 in (0, 1):
        on0 = a0 == a0_chosen
        lab((a0,), f'$A_0={a0}$', on0)
        for l1 in (0, 1):
            lab((a0, l1), f'$L_1={l1}$', on0)
            for a1 in (0, 1):
                x, y = pos[(a0, l1, a1)]
                on = on0 and f(l1) == a1
                ax.text(x + 0.08, y, f'$A_1={a1}$', ha='left', va='center', fontsize=6.4,
                        color=sp.INK if on else sp.CONTEXT, fontweight='bold' if on else 'normal')
    ax.set_xlim(-0.35, 3.75); ax.set_ylim(-3.45, 3.0); ax.axis('off')
    ax.set_title(title, loc='left', fontsize=8)

fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.5), gridspec_kw={'wspace': 0.05})
tree(axes[0], (1, lambda l1: 1), sp.BLUE, '始终治疗 $\\bar a=(1,1)$')
tree(axes[1], (0, lambda l1: 0), sp.VERMILLION, '从不治疗 $\\bar a=(0,0)$')
tree(axes[2], (0, lambda l1: l1), sp.GREEN, '动态策略 $g$：$L_1=1$ 时开始治疗')
for ax in axes:
    ax.text(0.5, -3.3, '时点 0：$L_0$、$A_0$', ha='center', fontsize=6.3, color=sp.INK2)
    ax.text(2.5, -3.3, '时点 1：$L_1$、$A_1$', ha='center', fontsize=6.3, color=sp.INK2)
sp.save(fig, 'figures/sup/S19-strategy-tree')
