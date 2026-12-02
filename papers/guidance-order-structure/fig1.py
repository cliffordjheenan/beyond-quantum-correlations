"""Figure 1: the sign structure of the guidance flow on the configuration plane.

Data from `crates/bohm-chsh/tests/sign_structure_figure.rs`, which checks every
emitted cell against the closed forms before writing: 15,416 of 15,416 sign
checks pass against a null of one half.

Built at the REVTeX single-column width of 3.375 in and not scaled afterwards.
"""

import numpy as np
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42,
})
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HALF = 6.0
ext = [-HALF, HALF, -HALF, HALF]

# Blue-white-orange, matching the companion paper's palette. Avoids red-green.
cmap = LinearSegmentedColormap.from_list(
    "bo", ["#1f4e79", "#7fa8c9", "#f2f2f2", "#eec89a", "#a34a1d"])


def load(name):
    return np.loadtxt(name, delimiter=",")


panels = [
    ("fig1-dv1dtau.csv",    r"(a)  $\partial v_1/\partial\tau$",  r"sign $=\,$sign $z_2$"),
    ("fig1-dv2dtau.csv",    r"(b)  $\partial v_2/\partial\tau$",  r"sign $=\,$sign $z_1$"),
    ("fig1-offdiag-lo.csv", r"(c)  $\partial v_1/\partial z_2$, $\theta=60^\circ$", r"sign $=\,-$"),
    ("fig1-offdiag-hi.csv", r"(d)  $\partial v_1/\partial z_2$, $\theta=120^\circ$", r"sign $=\,+$"),
]

fig, axes = plt.subplots(2, 2, figsize=(3.375, 3.5))
ims = []
for ax, (fn, label, note) in zip(axes.ravel(), panels):
    d = load(fn)
    # Symmetric log-like scaling: the sign is the content, the magnitude spans
    # orders, so compress with a signed cube root and normalise about zero.
    v = np.sign(d) * np.abs(d) ** (1 / 3)
    m = np.nanmax(np.abs(v))
    im = ax.imshow(v.T, origin="lower", extent=ext, cmap=cmap,
                   norm=TwoSlopeNorm(vmin=-m, vcenter=0.0, vmax=m),
                   interpolation="nearest", aspect="equal")
    ims.append(im)
    ax.axhline(0, color="k", lw=0.5, ls=(0, (3, 2)))
    ax.axvline(0, color="k", lw=0.5, ls=(0, (3, 2)))
    ax.set_xticks([-2, 0, 2]); ax.set_yticks([-2, 0, 2])
    ax.tick_params(length=2.2)
    ax.text(0.03, 1.04, label, transform=ax.transAxes, fontsize=7, va="bottom")
    ax.text(0.5, 0.03, note, transform=ax.transAxes, fontsize=6.2,
            ha="center", color="0.15",
            bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.2))

for ax in axes[1]:
    ax.set_xlabel(r"$z_1$")
for ax in axes[:, 0]:
    ax.set_ylabel(r"$z_2$")
for ax in axes[0]:
    ax.set_xticklabels([])
for ax in axes[:, 1]:
    ax.set_yticklabels([])

fig.subplots_adjust(wspace=0.10, hspace=0.16)
cb = fig.colorbar(ims[0], ax=axes, fraction=0.035, pad=0.03, aspect=34)
cb.set_ticks([])
cb.set_label("negative        zero        positive", fontsize=6)
cb.outline.set_linewidth(0.6)

fig.savefig("fig1.pdf", bbox_inches="tight", pad_inches=0.02)
fig.savefig("fig1-check.png", bbox_inches="tight", pad_inches=0.02, dpi=250)
print("wrote fig1.pdf and fig1-check.png")
for fn, label, _ in panels:
    d = load(fn)
    print(f"  {label[:28]:30} range [{d.min():+.3f}, {d.max():+.3f}]")
