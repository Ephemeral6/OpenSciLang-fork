"""Plot a nine-vertex control and the published per-language cost brackets."""
import csv
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

navy, blue, orange, gray = "#162F4A", "#176C86", "#BA481F", "#536A81"


def small(ax):
    ax.axis("off")
    ax.set(xlim=(-0.45, 2.45), ylim=(-0.62, 2.55))
    ax.set_aspect("equal")
    words = [["AB", "AB", "BC"], ["AB", "DD", "BC"], ["AB", "AC", "AC"]]
    for i, row in enumerate(words):
        for j, text in enumerate(row):
            x, y = j, 2-i
            for dx, dy in [(1, 0), (0, 1)]:
                if j+dx >= 3 or i+dy >= 3:
                    continue
                other = words[i+dy][j+dx]
                w = 2-len(set(text) & set(other))
                color = (gray, orange, blue)[w]
                ax.plot([x, x+dx], [y, y-dy], c=color, lw=1.7 if w == 0 else 2.6)
                ax.text(x+dx/2, y-dy/2, str(w), ha="center", va="center",
                        fontsize=12, weight="bold", color=color, zorder=6,
                        bbox=dict(facecolor="white", pad=2, edgecolor="none"))
            ax.scatter([x], [y], s=1260, zorder=4,
                       color=navy if text == "DD" else "#F1F5FA", ec=navy, lw=1.3)
            ax.text(x, y, text, ha="center", va="center", zorder=7, weight="bold",
                    color="white" if text == "DD" else navy, fontsize=12)
    ax.text(1, -0.53, "Edge sum 11     Joint minimum 12",
            color=navy, fontsize=12, ha="center")


def languages(ax, directory):
    with (directory/"bounds.csv").open(encoding="utf-8") as f:
        data = list(csv.DictReader(f))
    with (directory/"cohorts.csv").open(encoding="utf-8") as f:
        names = {r["language"]: r["name"] for r in csv.DictReader(f)}
    points = []
    for r in data:
        b, o, l, u = (int(r[k]) for k in ("base", "observed", "lower", "upper"))
        points.append(((l-b)/(o-b), (u-b)/(o-b), names[r["language"]]))
    points.sort(key=lambda t: (t[0]+t[1], t[0]))
    for i, (l, u, name) in enumerate(points, 1):
        if l == u:
            ax.scatter([i], [l], s=20, color=navy, zorder=3)
        else:
            ax.plot([i, i], [l, u], lw=2, c=orange, solid_capstyle="round")
        if i in (1, len(points)):
            ax.annotate(name, xy=(i, u), xytext=(32, 5) if i == 1 else (-20, 0),
                        textcoords="offset points", ha="left" if i == 1 else "right",
                        va="center", color=navy, fontsize=10,
                        arrowprops=dict(arrowstyle="-", lw=0.9, color=gray))
    ax.set(xlim=(-1, 82), ylim=(0, 0.085), xticks=[1, 20, 40, 60, 79])
    ax.set_xlabel("Languages ordered by interval midpoint", labelpad=10, color=gray, fontsize=11)
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.tick_params(colors=gray, length=0, pad=7)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DBE3EB")
    for spine in ax.spines.values():
        spine.set_visible(False)
    keys = [Line2D([0], [0], marker="o", linestyle="none", markerfacecolor=navy,
                   markeredgewidth=0, label="Exact minimum"),
            Line2D([0], [0], color=orange, linewidth=2.4, label="Lower to upper bound")]
    ax.legend(handles=keys, loc="upper left", frameon=False, fontsize=10, labelcolor=navy)


if __name__ == "__main__":
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.9), gridspec_kw={"width_ratios": [1, 1.48]})
    fig.subplots_adjust(left=0.025, right=0.98, top=0.83, bottom=0.15, wspace=0.17)
    small(a)
    languages(b, Path(sys.argv[1]))
    fig.text(0.061, 0.91, "Minimum changes on each edge", fontsize=13, color=navy, weight="bold")
    fig.text(0.462, 0.91, "Share of excess changes forced by the grid", fontsize=13, color=navy, weight="bold")
    fig.savefig(sys.argv[2], dpi=150, metadata={"Software": "Matplotlib"})
