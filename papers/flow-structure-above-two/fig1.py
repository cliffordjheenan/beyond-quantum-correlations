"""Figure 1 for papers/flow-structure-above-two.

The whole argument in one row: the off-diagonal Jacobian entry dv_1/dz_2 of
the guidance flow, on the configuration plane, at t = 0.10.

(a) d = 2, CGLMP amplitudes. One sign everywhere.
(b) d = 3, CGLMP amplitudes. Both signs, with the zero contour drawn.
(c) d = 3, a non-circulant TP2 kernel exp(-(k-l)^2/2). One sign again.

Panel (c) is the control and is why this is three panels and not two: it holds
the branch count at three and removes only the cyclic structure, so the sign
change in (b) cannot be attributed to there being more than two branches.

Data from crates/bohm-cglmp/tests/flow_figure_data.rs, which asserts the
single-signed and straddling features before writing the files, so the figure
cannot drift from the claim.

The colour scale is symmetric about zero and shared across panels, so a reader
compares them directly, and it is symmetric-logarithmic rather than linear.
That choice is load-bearing. Panel (b)'s positive peak is six times its
negative excursion, so on a linear symmetric scale the negative region -- the
entire content of the panel -- renders as a barely-tinted corner. The first
version of this figure did exactly that. A symlog norm gives the negative
region real colour without misrepresenting its magnitude, since the colourbar
carries its own tick labels.
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "axes.labelsize": 7,
})

WIDTH = 7.0            # two-column span, inches; built at final size
HEIGHT = 2.45


def load(name):
    with open(name) as fh:
        rows = [r for r in csv.reader(fh) if r and not r[0].startswith("#")]
    z2 = np.array([float(x) for x in rows[0][1:]])
    z1 = np.array([float(r[0]) for r in rows[1:]])
    vals = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    return z1, z2, vals


panels = [
    ("fig1a-d2-cglmp.csv", "(a)  $d=2$, CGLMP", r"minor $+0.1768$"),
    ("fig1b-d3-cglmp.csv", "(b)  $d=3$, CGLMP", r"worst minor $-9.84\times10^{-3}$"),
    ("fig1c-d3-tp2.csv", "(c)  $d=3$, TP$_2$ kernel", r"worst minor $+7.17\times10^{-3}$"),
]
data = [load(n) for n, _, _ in panels]

allv = np.concatenate([v.ravel() for _, _, v in data])
lim = float(np.max(np.abs(allv)))
LINTHRESH = 0.05
norm = matplotlib.colors.SymLogNorm(linthresh=LINTHRESH, vmin=-lim, vmax=lim, base=10)

fig, axes = plt.subplots(1, 3, figsize=(WIDTH, HEIGHT))
for ax, (z1, z2, v), (_, title, note) in zip(axes, data, panels):
    ext = [z2[0], z2[-1], z1[0], z1[-1]]
    im = ax.imshow(v, origin="lower", extent=ext, cmap="RdBu_r",
                   norm=norm, aspect="equal", interpolation="nearest")
    # The zero contour is the object of the figure; draw it only where it is
    # a real crossing, not where the field is uniformly one sign.
    if v.min() < 0.0 < v.max():
        ax.contour(z2, z1, v, levels=[0.0], colors="k", linewidths=0.7)
    ax.set_title(title, fontsize=7, pad=4)
    ax.set_xlabel(r"$z_2$")
    ax.text(0.5, -0.30, note, transform=ax.transAxes, ha="center", fontsize=6.2)
    ax.text(0.03, 0.965, f"range {v.min():+.3f} to {v.max():+.3f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=5.8,
            bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="none", alpha=0.82))
axes[0].set_ylabel(r"$z_1$")

fig.subplots_adjust(left=0.055, right=0.895, bottom=0.20, top=0.90, wspace=0.24)
cax = fig.add_axes([0.912, 0.20, 0.016, 0.70])
cb = fig.colorbar(im, cax=cax)
cb.set_label(r"$\partial v_1/\partial z_2$   (velocity per length)", fontsize=6.5)
cb.set_ticks([-1, -0.1, 0, 0.1, 1, 3])
cb.ax.set_yticklabels(["$-1$", "$-0.1$", "$0$", "$0.1$", "$1$", "$3$"])
cb.ax.tick_params(labelsize=6)
cb.outline.set_linewidth(0.6)

fig.savefig("fig1.pdf")
print(f"fig1.pdf written; shared symlog scale, limit {lim:.4f}, linthresh {LINTHRESH}")
for (n, _, _), (_, _, v) in zip(panels, data):
    print(f"  {n}: min {v.min():+.6f}  max {v.max():+.6f}")
