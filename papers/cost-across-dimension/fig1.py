"""Figure 1 for papers/cost-across-dimension.

(a) The class distribution of I_d at maximal entanglement and CGLMP's optimal
    settings, for d = 2, 3, 4. The point is the value set: d = 2 populates only
    even integers, d = 3 all integers, d = 4 multiples of 2/3. That is the
    parity structure the paper's argument turns on, shown before it is argued.

(b) The measured cost against dimension with the polytope floor beneath it.
    The two lines diverge: what the geometry permits gets cheaper, what the
    flow delivers gets more expensive.

Data: (a) from crates/bohm-cglmp/tests/figure_data.rs, a deterministic
quadrature on grids, which resolves values of small measure; (b) from the costs
in runs/2026-11-27-cost-of-the-algebraic-maximum-across-dimension-full.log
(crates/cglmp-guidance/tests/cost_of_the_algebraic_maximum_across_dimension.rs,
150,000 configurations from the Born distribution at each dimension), the values
the text reports, written into fig1b-cost-vs-dimension.csv.

The polytope floor is derived here rather than measured. Any distribution on
the value set with mean S obeys S >= 4q + v_min (1 - q) with v_min = -4, the
smallest attainable value at every d, giving q <= (S + 4) / 8 and hence a floor
of -ln((S + 4) / 8) on the cost.  Ensemble values are CGLMP's closed forms.
"""
import csv
import math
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
    "legend.fontsize": 6.5,
    "legend.frameon": False,
})

WIDTH = 3.375          # PRL single column, inches; built at final size
FIG = (WIDTH, 3.5)

ENSEMBLE = {                                    # CGLMP closed forms
    2: 2.0 * math.sqrt(2.0),
    3: 4.0 / (6.0 * math.sqrt(3.0) - 9.0),
    4: (2.0 / 3.0) * (math.sqrt(2.0) + math.sqrt(10.0 - math.sqrt(2.0))),
}
FLOOR = {d: -math.log((s + 4.0) / 8.0) for d, s in ENSEMBLE.items()}

def load(path):
    with open(path) as f:
        return [tuple(map(float, r)) for r in list(csv.reader(f))[1:]]

fig, (ax, bx) = plt.subplots(2, 1, figsize=FIG,
                             gridspec_kw={"height_ratios": [1.0, 1.15], "hspace": 0.62})

# ---- (a) which values I_d can take, and how much mass sits on each ---------
# Stems fail here: the extremal class carries two thirds of the measure and
# flattens everything else, hiding the value set, which is the point. One row
# per dimension, marker area proportional to Born measure, shows both.
colors = {2: "#1f4e79", 3: "#b45309", 4: "#6b21a8"}
# how many values I_d can take at all, from the enumeration over signalling
# assignments: five even integers at d = 2, nine integers at d = 3, thirteen
# multiples of 2/3 at d = 4. Fewer are realised by the flow.
ATTAINABLE = {2: 5, 3: 9, 4: 13}
for row, d in enumerate((2, 3, 4)):
    rows = load(f"fig1a-classes-d{d}.csv")
    y = 2 - row
    c = colors[d]
    ax.axhline(y, color="#e5e7eb", lw=0.5, zorder=0)
    for v, p in rows:
        filled = abs(v - 4.0) < 1e-9
        ax.scatter([v], [y], s=14 + 200 * p, color=c, zorder=3,
                   facecolor=c if filled else "white",
                   edgecolor=c, linewidth=0.7)
    ax.text(-4.9, y, f"$d={d}$", fontsize=7, va="center", ha="right", color=c)
    ax.text(4.75, y, f"{len(rows)} of {ATTAINABLE[d]}", fontsize=5.8, va="center",
            ha="left", color="#6b7280")

ax.set_xlabel(r"values of $I_d$ realised on the configuration plane")
ax.set_xlim(-5.9, 6.0)
ax.set_ylim(-0.55, 2.75)
ax.set_yticks([])
ax.set_xticks([-4, -3, -2, -1, 0, 1, 2, 3, 4])
for sp in ("left", "right", "top"):
    ax.spines[sp].set_visible(False)
ax.text(-5.9, 2.65, "(a)", fontsize=8, fontweight="bold", va="top")
ax.text(4.0, 2.62, "extremal", fontsize=5.8, ha="center", color="#374151")
ax.annotate("", xy=(4.0, 2.28), xytext=(4.0, 2.52),
            arrowprops=dict(arrowstyle="->", lw=0.5, color="#374151"))
# The explanatory line that used to sit here collided with the tick labels and
# duplicated the caption, which already states both conventions. Removed.

# ---- (b) cost against dimension ---------------------------------------------
rows = load("fig1b-cost-vs-dimension.csv")
ds = [int(r[0]) for r in rows]
tot = [r[4] for r in rows]
first = [r[2] for r in rows]
floors = [FLOOR[d] for d in ds]

bx.plot(ds, tot, "o-", color="#1f4e79", lw=1.1, ms=4, label="measured cost")
bx.plot(ds, first, "o--", color="#1f4e79", lw=0.7, ms=2.6, alpha=0.55,
        label=r"first term $-\ln q$ alone")
bx.plot(ds, floors, "s--", color="#9ca3af", lw=1.0, ms=3.4, label="polytope floor")
bx.fill_between(ds, floors, tot, color="#1f4e79", alpha=0.06)

for d, t in zip(ds, tot):
    bx.annotate(f"{t:.4f}", (d, t), textcoords="offset points",
                xytext=(0, 6), ha="center", fontsize=5.8, color="#1f4e79")
for d, f in zip(ds, floors):
    bx.annotate(f"{f:.4f}", (d, f), textcoords="offset points",
                xytext=(0, 5), ha="center", fontsize=5.8, color="#6b7280")

bx.set_xlabel("outcomes per wing, $d$")
bx.set_ylabel("cost (nats)")
bx.set_xticks([2, 3, 4])
bx.set_xlim(1.8, 4.25)
bx.set_ylim(0.115, 0.56)
bx.legend(loc="center right", handletextpad=0.5, borderpad=0.2, labelspacing=0.25)
bx.text(1.85, 0.545, "(b)", fontsize=8, fontweight="bold", va="top")

fig.savefig("fig1.pdf", bbox_inches="tight", pad_inches=0.02)
print("wrote fig1.pdf")
print("polytope floors, derived:", {d: round(v, 6) for d, v in FLOOR.items()})
print("measured totals        :", dict(zip(ds, [round(t, 6) for t in tot])))
