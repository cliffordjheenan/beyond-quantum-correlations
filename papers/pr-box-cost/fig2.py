"""Figure 2: the per-configuration integrand on the configuration plane at the
two optimal arrangements.

Data from `crates/bohm-chsh/tests/integrand_map.rs`, which writes `fig2-corr.txt`
and `fig2-cost.txt` as 400 by 400 character grids over (z1, z2) in [-5, 5]^2,
one character per cell: 'a' for w = -4, 'b' for -2, 'd' for +2. That test also
checks every class mass against its closed form before writing.

Built at the REVTeX single-column width of 3.375 in and not scaled afterwards.
"""

import numpy as np
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "pdf.fonttype": 42,
    }
)
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

CODE = {"a": -4, "b": -2, "c": 0, "d": 2, "e": 4}


def load(path):
    rows = [l.strip() for l in open(path) if l.strip() and not l.startswith("#")]
    return np.array([[CODE[ch] for ch in r] for r in rows], dtype=int)


w_corr = load("fig2-corr.txt")
w_cost = load("fig2-cost.txt")
HALF = 5.0
ext = [-HALF, HALF, -HALF, HALF]

# Born measure on the same grid, for the reported masses.
n = w_corr.shape[0]
z = -HALF + 2 * HALF * (np.arange(n) + 0.5) / n
Z1, Z2 = np.meshgrid(z, z, indexing="ij")
p = np.exp(-(Z1**2 + Z2**2) / 2.0)
p /= p.sum()


def masses(w):
    return {v: p[w == v].sum() for v in sorted(set(w.ravel().tolist()))}


m_corr, m_cost = masses(w_corr), masses(w_cost)

# Three classes only; ordered -4, -2, +2. Blue-grey-orange, no red-green pair.
cmap = ListedColormap(["#1f4e79", "#c9c9c9", "#e0a45e"])
norm = BoundaryNorm([-5, -3, 0, 3], cmap.N)

fig, axes = plt.subplots(1, 2, figsize=(3.375, 1.98), sharey=True)

panels = [
    (axes[0], w_corr, m_corr, r"(a)  $M=45^\circ$", 2.828427, 0.346574),
    (axes[1], w_cost, m_cost, r"(b)  $M=54.74^\circ$", 2.694301, 0.261624),
]

for ax, w, m, label, seq, cost in panels:
    ax.imshow(w.T, origin="lower", extent=ext, cmap=cmap, norm=norm,
              interpolation="nearest", aspect="equal")
    # The 1-sigma Born contour, so the reader can see where the measure sits.
    ax.contour(Z1, Z2, Z1**2 + Z2**2, levels=[1.0, 4.0], colors="k",
               linewidths=0.5, linestyles=[(0, (3, 2)), (0, (1, 2))])
    ax.set_xlim(-3, 3)
    ax.set_ylim(-3, 3)
    ax.set_xticks([-2, 0, 2])
    ax.set_yticks([-2, 0, 2])
    ax.set_xlabel(r"$z_1$")
    ax.text(0.03, 1.03, label, transform=ax.transAxes, fontsize=8, va="bottom")
    ax.tick_params(length=2.5)

axes[0].set_ylabel(r"$z_2$")

# One legend, keyed to the three classes, with the two mass columns.
handles = [
    plt.Rectangle((0, 0), 1, 1, fc="#1f4e79", ec="none"),
    plt.Rectangle((0, 0), 1, 1, fc="#c9c9c9", ec="none"),
    plt.Rectangle((0, 0), 1, 1, fc="#e0a45e", ec="none"),
]
labels = [
    r"$w=-4$   %.3f | %.3f" % (m_corr[-4], m_cost[-4]),
    r"$w=-2$   %.3f | %.3f" % (m_corr[-2], m_cost[-2]),
    r"$w=+2$   %.3f | %.3f" % (m_corr[2], m_cost[2]),
]
leg = fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False,
                 fontsize=6.2, handlelength=0.9, handleheight=0.9,
                 columnspacing=0.9, handletextpad=0.4,
                 bbox_to_anchor=(0.5, -0.075))

fig.subplots_adjust(wspace=0.10)
fig.savefig("fig2.pdf", bbox_inches="tight", pad_inches=0.02)
fig.savefig("fig2-check.png", bbox_inches="tight", pad_inches=0.02, dpi=260)

print("wrote fig2.pdf and fig2-check.png")
for name, m, seq in [("correlation-optimal", m_corr, 2.828427),
                     ("cost-optimal", m_cost, 2.694301)]:
    inter = m[-2], m[2]
    print(f"{name}: masses {dict(sorted(m.items()))}")
    print(f"  intermediate imbalance {abs(inter[0]-inter[1]):.6f}, "
          f"4q = {4*m[-4]:.6f}, |S_eq| closed form {seq:.6f}, "
          f"measured {sum(v*k for k,v in m.items()):.6f}")
