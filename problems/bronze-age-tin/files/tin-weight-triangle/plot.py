"""Optional. Draw normalized nearest-neighbor regions, with ties on their boundaries."""
import sys
from itertools import product
from math import sqrt

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from source import read
from joint import BASE, constraints, feasible
from triangle import TRI, planes, share


def xy(w):
    return ((w[1]+0.5*w[2])/sum(w), sqrt(3)/2*w[2]/sum(w))


def path(poly):
    return tuple(zip(*(xy(p) for p in [*poly, poly[0]])))


def draw(ax, rows, blocks, title, mark):
    ids = tuple(i for i, r in enumerate(rows) if r["B"] == "P2B")
    tabs = list(planes(rows, blocks))
    sets = [[constraints(tabs[i], j) for j in ids if i != j] for i in ids]
    ax.set_xlim(-0.12, 1.12)
    ax.set_ylim(-0.10, 1.095)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.fill(*path(TRI), color="#f5f7fa")
    for i in range(3):
        for k in range(1, 5):
            v = [(k, 5-k, 0), (k, 0, 5-k)]
            ax.plot(*zip(*(xy(t[i:]+t[:i]) for t in v)), color="#d9e1ea", lw=0.7)
    ax.plot(*path(TRI), color="#778495", lw=1)
    for i in [2, 1, 0]:
        for lines in sets[i]:
            poly = feasible(lines)
            if poly:
                ax.fill(*path(poly), color=COLORS[i], alpha=0.24)
                ax.plot(*path(poly), color=COLORS[i], lw=2.2, linestyle=STYLES[i])
    total = 0
    for part in product(*sets):
        poly = feasible(u for lines in part for u in lines)
        if poly:
            total += share(poly)
            ax.fill(*path(poly), facecolor="#17283c", zorder=5)
    if total:
        ax.scatter(*xy(mark), s=42, color="white", zorder=6, edgecolor="#17283c", linewidths=1.5)
    else:
        ax.annotate("KW 2329", xy=xy(mark), xytext=(0.72, 0.72), ha="left",
                    va="center", color=COLORS[0], weight="bold", fontsize=10,
                    arrowprops={"arrowstyle": "-", "color": COLORS[0], "lw": 1.2})
    ax.text(0.5, 1.055, title, ha="center", color="#17283c", fontsize=15, weight="bold")
    pct = f"{float(total):.3%}" if total else "0%"
    ax.text(0.5, 0.981, "Shared area   "+pct, ha="center", color="#46586f", fontsize=12)
    for x, y, s in [(0, -0.055, "Pb ratios"), (1, -0.055, "Sn isotope"), (0.5, 0.894, "Elements")]:
        ax.text(x, y, s, ha="center", color="#384d65", fontsize=11)


COLORS = ["#b63816", "#007a65", "#3857bb"]
STYLES = ["solid", "dashed", "solid"]

if __name__ == "__main__":
    rows = [r for r in read(sys.argv[1]) if r["B"] != "Unknown"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.1))
    fig.subplots_adjust(left=0.015, right=0.985, bottom=0.117, top=0.973, wspace=0.03)
    draw(axes[0], rows, BASE, "All 22 columns", (1, 4, 12))
    draw(axes[1], rows, ("EG", "H", BASE[2]), r"Without $^{207}$Pb/$^{204}$Pb", (1, 5, 1))
    keys = [Line2D([0], [0], lw=2.6, color=color, linestyle=style, label=label)
            for color, style, label in zip(COLORS, STYLES, ("KW 2329", "KW 2332", "KW 2365"))]
    keys += [Patch(color="#17283c", label="All three"),
             Line2D([0], [0], color="#17283c", linestyle="none", marker="o",
                    markerfacecolor="white", label="Weights (1, 5, 1)")]
    fig.legend(handles=keys, loc="lower center", ncol=5, frameon=False, fontsize=11,
               bbox_to_anchor=(0.5, 0.012), labelcolor="#253749")
    fig.savefig(sys.argv[2], dpi=160, metadata={"Software": "Matplotlib"})
