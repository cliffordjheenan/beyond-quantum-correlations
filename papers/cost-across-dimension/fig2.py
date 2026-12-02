"""Figure 2 for papers/cost-across-dimension: the cost and the influence.

The claim is that the cost does not track the strength of the nonlocal
influence: across the same state family the cost has an interior extremum while
|dv_1/dz_2| -- the dependence of one wing's guidance velocity on the other's
coordinate, which vanishes identically for a product state -- is strictly
monotone. A quantity with an interior extremum is not a function of a monotone
one.

A NOTE ON A DISCARDED VERSION. The first draft plotted both curves normalised
to their own ranges on one axis. That is dishonest here: the turnover is
0.010635 nats deep in a range of 0.229, and normalisation renders it as a deep
V. Both quantities are now shown in their own units on separate panels, at true
scale, with an inset for the turnover region labelled with its own axis so the
depth is read rather than inferred.

Data from crates/bohm-cglmp/tests/figure_data.rs.
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.labelsize": 7, "legend.fontsize": 6.3, "legend.frameon": False,
})

def load(d):
    with open(f"fig2-cost-vs-influence-d{d}.csv") as f:
        rows = [tuple(map(float, r)) for r in list(csv.reader(f))[1:]]
    return [r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows]

fig, (ax, bx) = plt.subplots(2, 1, figsize=(3.375, 3.6), sharex=True,
                             gridspec_kw={"hspace": 0.13})

C3, C4 = "#1f4e79", "#7ba7cc"
styles = {3: (C3, "-", "o"), 4: (C4, "--", "s")}

# ---- top: the cost, in nats, at true scale ----------------------------------
for d in (3, 4):
    g, cost, _ = load(d)
    c, ls, mk = styles[d]
    ax.plot(g, cost, ls, color=c, lw=1.1, marker=mk, ms=3.0, label=f"$d={d}$")
    j = min(range(len(cost)), key=lambda i: cost[i])
    ax.plot([g[j]], [cost[j]], marker=mk, ms=7, mfc="none", mec=c, mew=1.0, zorder=4)
ax.set_ylabel("cost (nats)")
ax.legend(loc="lower left", handletextpad=0.5, labelspacing=0.25)
ax.text(0.575, 0.712, "(a)  cost", fontsize=7.5, fontweight="bold", va="top")
ax.set_ylim(0.39, 0.76)

# inset: the turnover at a scale where its depth is legible
ins = ax.inset_axes([0.52, 0.52, 0.44, 0.42])
for d in (3, 4):
    g, cost, _ = load(d)
    c, ls, mk = styles[d]
    sel = [(x, y) for x, y in zip(g, cost) if 0.82 <= x <= 1.10]
    ins.plot([p[0] for p in sel], [p[1] for p in sel], ls, color=c, lw=0.9,
             marker=mk, ms=2.4)
ins.axvline(1.0, color="#9ca3af", lw=0.5, ls=":")
ins.set_xlim(0.83, 1.09)
ins.set_xticks([0.9, 1.0])
ins.set_ylim(0.418, 0.478)
ins.set_yticks([0.43, 0.45, 0.47])
ins.tick_params(labelsize=5.2, length=2, pad=1)
ins.set_title("turnover, nats", fontsize=5.4, pad=2)

# ---- bottom: the influence, in its own units, at true scale ------------------
for d in (3, 4):
    g, _, inf = load(d)
    c, ls, mk = styles[d]
    bx.plot(g, inf, ls, color="#b45309" if d == 3 else "#e0a458",
            lw=1.1, marker=mk, ms=3.0, label=f"$d={d}$")
bx.set_ylabel(r"$\langle |\partial v_1/\partial z_2| \rangle$")
bx.set_xlabel(r"Schmidt parameter $\gamma$")
bx.legend(loc="lower right", handletextpad=0.5, labelspacing=0.25,
          bbox_to_anchor=(0.98, 0.06))
bx.text(0.575, 1.87, "(b)  influence", fontsize=7.5, fontweight="bold", va="top")
bx.set_ylim(0.72, 1.95)

for a in (ax, bx):
    a.axvline(1.0, color="#9ca3af", lw=0.6, ls=":", zorder=0)
bx.text(0.995, 1.86, r"$\gamma=1$", fontsize=5.6, color="#6b7280", ha="right", va="top")
ax.set_xlim(0.56, 1.20)

fig.savefig("fig2.pdf", bbox_inches="tight", pad_inches=0.02)
print("wrote fig2.pdf")
for d in (3, 4):
    g, cost, inf = load(d)
    j = min(range(len(cost)), key=lambda i: cost[i])
    k = g.index(1.0) if 1.0 in g else None
    depth = (cost[k] - cost[j]) if k is not None else float("nan")
    print(f"  d={d}: cost {min(cost):.6f}-{max(cost):.6f} nats, min at gamma={g[j]:.2f}, "
          f"depth below gamma=1 is {depth:.6f}")
    print(f"        influence {min(inf):.6f}-{max(inf):.6f}, monotone increasing: "
          f"{all(inf[i] <= inf[i+1] for i in range(len(inf)-1))}")
