"""Render the two aggregate panels. Arguments: errors.csv new_figure.png
Requires matplotlib and a Chinese font. The cross-table comes from sensitivity.py.
"""
import csv
from pathlib import Path
from statistics import mean
import sys

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Rectangle


def draw(errors, output):
    families = {f.name for f in font_manager.fontManager.ttflist}
    options = ["Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC",
               "PingFang SC", "WenQuanYi Zen Hei", "SimHei"]
    font = next((f for f in options if f in families), None)
    if not font:
        raise ValueError("A Chinese font is required. See font options in figure.py.")
    ink, muted, teal, orange = "#142e40", "#4d6270", "#006e70", "#b44017"
    mpl.rcParams.update({"font.family": font, "font.size": 12, "text.color": ink,
                         "axes.labelcolor": ink, "xtick.color": muted, "ytick.color": muted})
    with errors.open(encoding="utf-8") as file:
        rates = {int(r["language"]): (100*float(r["D"]), 100*float(r["H"]))
                 for r in csv.DictReader(file)}
    if len(rates) != 47 or [i for i, (d, h) in rates.items() if d <= h] != [20]:
        raise ValueError("Expected the primary test-language errors")
    fig = plt.figure(figsize=(13.3, 5.95), facecolor="white")
    for x, letter, title, sub in [
        (.035, "A", "两张色片的词频相同，11 人换了词", "Cavineña  ·  25 人  ·  格内为人数，橙色表示换词"),
        (.505, "B", "47 种留出语言中，46 种的误差变小", "每点代表一种语言  ·  虚线下方用 H 估计更准")]:
        fig.text(x, .912, letter, color=teal, weight="bold", size=17)
        fig.text(x+.032, .912, title, weight="bold", size=15.8)
        fig.text(x, .844, sub, color=muted, size=12)
    fig.add_artist(plt.Line2D([.469, .469], [.08, .95], color="#dce6e8", lw=1))
    table = plt.axes([.026, .142, .419, .647])
    table.set(xlim=(-1.6, 4.1), ylim=(4.0, -.88))
    table.axis("off")
    grid = [[13, 5, 0], [4, 1, 1], [1, 0, 0]]
    assert list(map(sum, grid)) == list(map(sum, zip(*grid))) == [18, 6, 1]
    assert sum(grid[i][i] for i in range(3)) == 14
    for i, code in enumerate(["PU", "JA", "SA", "合计"]):
        label = "E4 · " + code if i < 3 else code
        table.text(-.19, i+.5, label, ha="right", va="center", color=muted, size=12)
        table.text(i+.5, -.36, label.replace("E4", "E5"), ha="center", va="center",
                   color=muted, size=12)
        for j in range(4):
            if i == 3 or j == 3:
                number = [18, 6, 1, 25][min(i, j)]
                color, bg = ink, "white"
            elif i == j:
                number = grid[i][j]
                color, bg = teal, "#dff1ef"
            else:
                number = grid[i][j]
                color, bg = (orange, "#fce9dd") if number else (muted, "#f3f6f7")
            table.add_patch(Rectangle((j+.02, i+.02), .96, .96, fc=bg, ec="none"))
            table.text(j+.5, i+.5, number, ha="center", va="center", size=15,
                       color=color, weight="bold" if number else "normal")
    table.axvline(3, ymax=.97, color="#c9d7dc")
    table.axhline(3, xmin=.06, xmax=.99, color="#c9d7dc")
    fig.text(.044, .068, "同词  13 + 1 + 0 = 14", color=teal, weight="bold")
    fig.text(.239, .068, "换词  5 + 4 + 1 + 1 = 11", color=orange, weight="bold")

    ax = fig.add_axes([.565, .18, .407, .585])
    ax.set(xlim=(0, 28), ylim=(0, 12), xticks=range(0, 29, 4), yticks=range(0, 13, 2))
    ax.spines[["top", "right"]].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#b4c4cb")
    ax.grid(axis="y", color="#e4ecef", lw=.9, zorder=0)
    ax.tick_params(length=0, pad=6, labelsize=11)
    ax.set_xlabel("直接用词频差 D 的平均绝对误差（百分点）", labelpad=9)
    ax.set_ylabel("用 H 的平均绝对误差（百分点）", labelpad=9)
    ax.plot([0, 12], [0, 12], color="#78919a", lw=1.25, ls=(0, (4, 3)))
    for i, (d, h) in rates.items():
        ax.scatter(d, h, s=62 if i == 20 else 43, c=orange if i == 20 else teal,
                   marker="D" if i == 20 else "o", alpha=.92, ec="white", lw=.7, zorder=4)
    ax.annotate("Candoshi", rates[20], xytext=(-5, 12), textcoords="offset points",
                ha="right", color=orange, weight="bold", size=11)
    ax.annotate("Ucayali Campa", rates[18], xytext=(2, -20), textcoords="offset points",
                ha="right", color=muted, size=10.5)
    x, y = zip(*rates.values())
    ax.text(.99, .93, f"均值   {mean(x):.2f}  →  {mean(y):.2f}", ha="right",
            va="center", transform=ax.transAxes, color=ink, size=12, weight="bold")
    with output.open("xb") as out:
        fig.savefig(out, dpi=155, format="png")
    plt.close(fig)


if __name__ == "__main__":
    draw(*map(Path, sys.argv[1:]))
