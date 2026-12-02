"""Figure 2 for papers/flow-structure-above-two.

The criterion against the behaviour, as the measurement setting is swept.

(a) The worst 2x2 minor of the squared-amplitude matrix w. At d = 2 there is
    one minor and it crosses zero once, at phi = 1/2, which is derivable in
    closed form: the minor is f(0)^2 - f(1)^2 with f(0) = 1/(16 sin^2(pi phi/2))
    and f(1) = 1/(16 cos^2(pi phi/2)), positive exactly when |tan(pi phi/2)| < 1.
    At d = 3 and d = 4 the worst minor is negative at every phase, which is the
    circulant obstruction: it is not that these settings happen to fail the
    criterion, it is that no setting can satisfy it.

(b) The range of dv_1/dz_2 over the configuration plane on the same axis. The
    d = 2 band sits on one side of zero and flips side exactly where its minor
    changes sign; the d = 3 and d = 4 bands straddle zero at every phase.

Reading the two panels together is the point: the criterion in (a) predicts the
behaviour in (b), including the location of the d = 2 flip.

Data from crates/bohm-cglmp/tests/flow_figure_data.rs, which asserts that the
d = 3 and d = 4 minors are negative at every sampled phase and that the d = 2
minor crosses once, at 1/2 to within 0.01, before writing the file.

Note on the vertical scale in (a): the minors span three orders of magnitude
across d, so a symmetric logarithmic scale is used, with the linear region
around zero marked. A plain linear scale renders the d = 3 and d = 4 curves as
a flat line on the axis and hides that they are strictly negative, which is the
panel's whole content.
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
    "legend.fontsize": 6.2,
    "legend.frameon": False,
})

WIDTH = 3.375
HEIGHT = 3.5

with open("fig2-minor-vs-phase.csv") as fh:
    rows = [r for r in csv.reader(fh) if r and not r[0].startswith("#")]
head, body = rows[0], np.array([[float(x) for x in r] for r in rows[1:]])
col = {name: i for i, name in enumerate(head)}
phi = body[:, col["phi"]]

COLOURS = {2: "#1b1b1b", 3: "#c0392b", 4: "#2471a3"}
STYLE = {2: "-", 3: "--", 4: "-."}

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(WIDTH, HEIGHT), sharex=True)

# Curves are labelled directly at their right-hand ends rather than through a
# legend: the axes are narrow enough that a three-entry legend was clipped, and
# a direct label cannot be misread against the wrong curve.
for d in (2, 3, 4):
    y = body[:, col[f"minor_d{d}"]]
    ax1.plot(phi, y, STYLE[d], color=COLOURS[d], lw=1.0)
    ax1.annotate(f"$d={d}$", xy=(phi[-1], y[-1]), xytext=(-2, {2: 4, 3: -10, 4: 4}[d]),
                 textcoords="offset points", ha="right", fontsize=6.2, color=COLOURS[d])
ax1.axhline(0.0, color="0.55", lw=0.5, zorder=0)
ax1.set_yscale("symlog", linthresh=1e-3)
ax1.set_ylabel("worst $2\\times2$ minor of $w$")
ax1.text(0.02, 0.94, "(a)", transform=ax1.transAxes, va="top", fontsize=7.5)
cross = 0.5
ax1.axvline(cross, color="0.55", lw=0.5, ls=":", zorder=0)
ax1.annotate(r"$\phi=1/2$", xy=(cross, 0.0), xytext=(cross + 0.035, 0.30),
             textcoords=("data", "axes fraction"), fontsize=6.2,
             arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4"))

# Only the lower edge of each band is drawn as a solid trace, because the
# lower edge is where the sign question lives; the upper edge is drawn faintly
# for context. Filling all three bands rendered them as one grey mass.
for d in (2, 3, 4):
    lo = body[:, col[f"lo_d{d}"]]
    hi = body[:, col[f"hi_d{d}"]]
    ax2.plot(phi, hi, STYLE[d], color=COLOURS[d], lw=0.6, alpha=0.45)
    ax2.plot(phi, lo, STYLE[d], color=COLOURS[d], lw=1.1)
    # Labelled at the left edge, where the three lower edges are well
    # separated; at the right edge they converge and the labels collide.
    j = 12
    ax2.annotate(f"$d={d}$", xy=(phi[j], lo[j]), xytext=(3, {2: 4, 3: 4, 4: 4}[d]),
                 textcoords="offset points", ha="left", fontsize=6.2, color=COLOURS[d])
ax2.axhline(0.0, color="0.55", lw=0.5, zorder=0)
ax2.axvline(cross, color="0.55", lw=0.5, ls=":", zorder=0)
ax2.set_yscale("symlog", linthresh=1e-2)
ax2.set_xlabel(r"setting phase $\phi$")
ax2.set_ylabel(r"range of $\partial v_1/\partial z_2$")
ax2.text(0.02, 0.94, "(b)", transform=ax2.transAxes, va="top", fontsize=7.5)
ax2.set_xlim(phi[0], phi[-1])

fig.subplots_adjust(left=0.20, right=0.975, bottom=0.10, top=0.985, hspace=0.09)
fig.savefig("fig2.pdf")

for d in (2, 3, 4):
    m = body[:, col[f"minor_d{d}"]]
    lo = body[:, col[f"lo_d{d}"]]
    hi = body[:, col[f"hi_d{d}"]]
    straddle = int(np.sum((lo < 0) & (hi > 0)))
    print(f"d = {d}: minor from {m.min():+.4e} to {m.max():+.4e}; "
          f"straddles zero at {straddle}/{len(phi)} phases")
