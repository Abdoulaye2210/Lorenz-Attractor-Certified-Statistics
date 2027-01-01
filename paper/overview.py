"""Draws paper/overview.png, the picture at the head of the README, from runs/five.json and simulations/sim_28.npy.

    python3 paper/overview.py
"""

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parents[1]
BRICK, LENGTH = "#EC7063", 15000     # length of one interval, in time units
INK, DARK = "#3A3F44", "#667077"                        # letters; reference lines and marks
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "font.size": 12, "axes.labelsize": 13, "axes.titlesize": 12.5, "legend.fontsize": 11.5, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "axes.linewidth": 0.7, "axes.edgecolor": "#8A9095", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#8A9095", "ytick.color": "#8A9095", "xtick.labelcolor": INK, "ytick.labelcolor": INK, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "axes.grid": True, "grid.color": "#E9ECEE", "grid.linewidth": 0.7, "axes.axisbelow": True, "lines.solid_capstyle": "round", "legend.frameon": False})


def panel(fig, left, bottom, width, height):
    """Axes at a place given in inches."""
    w, h = fig.get_size_inches()
    return fig.add_axes([left / w, bottom / h, width / w, height / h])


def legend(fig, handles, y, **options):
    """Legend below the axes; y is its upper side in inches."""
    w, h = fig.get_size_inches()
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.515, y / h), ncols=len(handles), borderaxespad=0, borderpad=0.5, **options)


def name(ax, text, at, curve, near, color):
    """Text at the point `at`, with an arrow to the point of the curve closest to `near`."""
    p = np.column_stack(curve); i = np.hypot(*(ax.transData.transform(p) - ax.transData.transform(near)).T).argmin()
    ax.annotate(text, p[i], xytext=at, color=INK, ha="center", va="center", fontsize=11.5, linespacing=1.15, zorder=20, bbox=dict(fc="white", ec="none", pad=2),
                arrowprops=dict(arrowstyle="-|>,head_length=0.62,head_width=0.22", mutation_scale=13, lw=1.0, color=color, shrinkA=0, shrinkB=1.5))


proved = json.loads((ROOT / "runs" / "five.json").read_text())["28.00"]
values = np.load(ROOT / "simulations" / "sim_28.npy")

fig = plt.figure(figsize=(7.0, 4.35))
for n, (left, mean, variance, label, ticks, digits, top, title) in enumerate((
        (0.72, proved["lam"], proved["cov"]["XX"], "exponent over 15000 time units", [0.902, 0.904, 0.906, 0.908, 0.910], "%.3f", 400, "(a) Lyapunov exponent"),
        (4.1, proved["nu"], proved["cov"]["YY"], "mean of $z$ over 15000 time units", [23.53, 23.55, 23.57], "%.2f", 68, "(b) mean of $z$"))):
    m, s = sum(mean) / 2, (sum(variance) / 2 / LENGTH) ** 0.5
    ax = panel(fig, left, 1.15, 2.75, 2.85)
    x = np.linspace(m - 4.3 * s, m + 4.3 * s, 500); y = np.exp(-(((x - m) / s) ** 2) / 2) / (s * np.sqrt(2 * np.pi))
    ax.hist(values[:, n], bins=60, density=True, color="#D6ECF8", edgecolor="#8EC7E8", linewidth=0.7)
    ax.plot(x, y, color=BRICK, lw=2.6)
    ax.set(xlim=(x[0], x[-1]), ylim=(0, top), xticks=ticks)
    ax.set_xlabel(label, fontsize=12); ax.set_ylabel("density" if n == 0 else "")
    ax.xaxis.set_major_formatter(FormatStrFormatter(digits))
    ax.set_title(title, loc="left")
    name(ax, "certified\nnormal law", (m + 2.65 * s, 0.83 * y.max()), (x, y), (m + 1.15 * s, 0.52 * y.max()), BRICK)
legend(fig, [Line2D([], [], color=BRICK, lw=2.6, label="normal density with the certified mean and variance"), Patch(fc="#D6ECF8", ec="#8EC7E8", lw=0.8, label=f"{len(values)} simulated values")], 0.5, columnspacing=1.6)
fig.savefig(ROOT / "paper" / "overview.png", dpi=240)
