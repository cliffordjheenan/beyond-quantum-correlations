"""Figure 1: the two optima on the one-parameter family of setting
arrangements, and their displacement.

Curves are the closed forms. Points are measured by
`crates/bohm-chsh/tests/family_sweep.rs` at 400 grid points per axis with an
adaptive Dormand-Prince 5(4) integrator at rtol 1e-10, atol 1e-12, and an
outcome map constructed equivariant under reflection through the origin.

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
        "legend.fontsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "pdf.fonttype": 42,
    }
)
import matplotlib.pyplot as plt

# Measured, from tests/family_sweep.rs. Columns: M, q, cost, |S_eq|.
measured = np.array(
    [
        [0.350000, 0.217311, 1.526425, 2.297491],
        [0.426667, 0.308549, 1.175875, 2.422924],
        [0.503333, 0.404852, 0.904234, 2.549602],
        [0.580000, 0.498987, 0.695175, 2.658325],
        [0.656667, 0.587967, 0.531085, 2.753214],
        [0.733333, 0.662854, 0.411201, 2.803786],
        [0.810000, 0.720293, 0.328097, 2.815130],
        [0.886667, 0.755355, 0.280567, 2.771397],
        [0.963333, 0.763989, 0.269201, 2.664218],
        [1.040000, 0.745934, 0.293119, 2.501003],
    ]
)

M = np.linspace(0.30, np.pi / 3, 600)
s_eq = 3 * np.cos(M) - np.cos(3 * M)
cost = -np.log((np.cos(M) - np.cos(3 * M)) / 2)

m_corr = np.pi / 4
m_cost = np.arccos(1 / np.sqrt(3))
s_max = 2 * np.sqrt(2)
c_min = np.log(3 * np.sqrt(3) / 4)

# Quadrature error: worst correlator deviation 7.364e-3 over four correlators
# for the correlation; the measured spread of the cost against its closed form
# over the sweep for the cost.
err_s = 4 * 7.364e-3
err_c = 0.0164

fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(3.375, 3.6), sharex=True, gridspec_kw={"hspace": 0.12}
)

for ax in (ax1, ax2):
    ax.axvline(m_corr, color="0.75", lw=0.6, ls=(0, (4, 2)), zorder=0)
    ax.axvline(m_cost, color="0.45", lw=0.6, ls=(0, (1, 1.5)), zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

ax1.plot(M, s_eq, color="#1f4e79", lw=1.2, zorder=2)
ax1.errorbar(
    measured[:, 0],
    measured[:, 3],
    yerr=err_s,
    fmt="o",
    ms=2.8,
    mfc="white",
    mec="#1f4e79",
    mew=0.8,
    ecolor="#1f4e79",
    elinewidth=0.6,
    capsize=1.4,
    zorder=3,
)
ax1.axhline(s_max, color="0.75", lw=0.6, ls=(0, (4, 2)), zorder=0)
ax1.set_ylabel(r"equilibrium $|S|$")
ax1.set_ylim(2.20, 2.95)
ax1.text(0.315, s_max + 0.015, r"$2\sqrt{2}$", fontsize=7, color="0.35")
ax1.text(0.015, 1.02, "(a)", transform=ax1.transAxes, fontsize=8, va="bottom")

ax2.plot(M, cost, color="#a34a1d", lw=1.2, zorder=2)
ax2.errorbar(
    measured[:, 0],
    measured[:, 2],
    yerr=err_c,
    fmt="s",
    ms=2.6,
    mfc="white",
    mec="#a34a1d",
    mew=0.8,
    ecolor="#a34a1d",
    elinewidth=0.6,
    capsize=1.4,
    zorder=3,
)
ax2.axhline(c_min, color="0.75", lw=0.6, ls=(0, (4, 2)), zorder=0)
ax2.set_ylabel("cost (nats)")
ax2.set_xlabel(r"$M$ (rad), with setting differences $\{M,M,M,3M\}$")
ax2.set_ylim(0.0, 1.95)
ax2.text(0.315, c_min + 0.05, r"$\ln(3\sqrt{3}/4)$", fontsize=7, color="0.35")
ax2.text(0.015, 1.02, "(b)", transform=ax2.transAxes, fontsize=8, va="bottom")

ax2.annotate(
    "",
    xy=(m_corr, 1.72),
    xytext=(m_cost, 1.72),
    arrowprops=dict(arrowstyle="<->", lw=0.7, color="0.35"),
)
ax2.text(
    (m_corr + m_cost) / 2,
    1.77,
    r"$9.7^\circ$",
    ha="center",
    fontsize=7,
    color="0.35",
)

ax2.set_xlim(0.30, np.pi / 3)
ax2.set_xticks([0.4, 0.6, m_corr, m_cost])
ax2.set_xticklabels(["0.4", "0.6", r"$\pi/4$", r"$M_{\min}$"])

fig.savefig("fig1.pdf", bbox_inches="tight", pad_inches=0.02)
print("wrote fig1.pdf")
print(f"correlation optimum  M = {m_corr:.6f} rad = {np.degrees(m_corr):.3f} deg, |S| = {s_max:.6f}")
print(f"cost optimum         M = {m_cost:.6f} rad = {np.degrees(m_cost):.3f} deg, cost = {c_min:.6f} nats")
print(f"separation           {np.degrees(m_cost - m_corr):.3f} deg")
print(f"equilibrium |S| at the cost optimum: {3*np.cos(m_cost) - np.cos(3*m_cost):.6f}")
