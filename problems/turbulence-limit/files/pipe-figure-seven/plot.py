"""Plot comparisons and uncertainty intervals, without reusing paper art."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

navy, sea, rust, gray, grid = "#192e48", "#026e72", "#ac421d", "#576b81", "#e3e9ed"


def main(out, path):
    def read(s):
        with (out/(s+".csv")).open() as f:
            return list(csv.DictReader(f))
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "text.color": navy, "xtick.color": gray, "ytick.color": navy,
                         "axes.labelcolor": navy, "axes.titlecolor": navy,
                         "axes.titleweight": "bold"})
    fig = plt.figure(figsize=(10.8, 6.75))
    gs = fig.add_gridspec(2, 2, left=.10, right=.945, bottom=.186, top=.778,
                          wspace=.67, hspace=.76, width_ratios=[.9, 1.22])
    a = fig.add_subplot(gs[:, 0])
    fig.text(.037, .928, "Which pipe profiles agree with the published figure?",
             size=18, weight="bold")
    fig.text(.037, .869, "Markers were read from two PDF editions. Axes allow half a plotting step of rounding.",
             color=gray, size=11.2)
    def style(ax):
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=grid)
        ax.tick_params(length=0, pad=7)
    style(a)
    a.set_title("Figure 7   /   Vertical mismatches", loc="left", pad=18)
    base = [r for r in read("agreement") if r["field"] == "y_profile"]
    a.set_yticks(range(6), [r["case"] for r in base])
    for i, r in enumerate(base):
        n, k = int(r["n"]), int(r["outside"])
        a.barh(i, 1, height=.46, color="#edf2f3")
        if k:
            a.barh(i, k/n, height=.46, color=rust)
        a.text(1.04, i, f"{k} / {n}", va="center", color=rust if k else sea,
               fontsize=10, weight="bold")
    a.set_xlim(0, 1.38)
    a.set_ylim(5.55, -.55)
    a.set_xticks([0, .25, .5, .75, 1], ["0", "25", "50", "75", "100"])
    a.set_xlabel("Outside the fixed rounding interval (%)", labelpad=12)

    for i, tag in enumerate(["C", "F"]):
        ax = fig.add_subplot(gs[i, 1])
        style(ax)
        v = next(r for r in read("height") if r["case"] == tag and r["spacing"] == "markers"
                 and float(r["tolerance"]) == .25)
        lines = [("Fig. 7", float(v["free_low"]), float(v["free_high"]))]
        if tag == "C":
            q = read("eleven_heights")[0]
            lines += [("Fig. 11(c)", float(q["lower"]), float(q["upper"]))]
        vals = [float(v[key]) for key in ("table", "profile")]
        lo, hi = min([x[1] for x in lines]+vals), max([x[2] for x in lines]+vals)
        diff = hi-lo
        ax.set_xlim(lo-.085*diff, hi+.085*diff)
        ax.set_ylim(-.55, len(lines)+1.45)
        ax.set_title(f"Case {tag}   /   Near-wall variance peak", loc="left", pad=15)
        for j, (title, x, y) in enumerate(lines):
            ax.plot([x, y], [j+2]*2, marker="|", mew=1.9, ms=12, lw=3, color=navy)
        ax.set_yticks(range(2+len(lines)), ["Profile", "Summary"]+[x[0] for x in lines])
        for j, (x, color) in enumerate([(vals[1], rust), (vals[0], sea)]):
            ax.plot(x, j, "D", ms=6, color=color)
            side = 1 if x < (lo+hi)/2 else -1
            ax.text(x+side*diff*.045, j, f"{x:.6f}", va="center",
                    ha="left" if side == 1 else "right", color=color, weight="bold")
        ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    fig.text(.037, .073, "Navy bars bound heights from ticks and peak markers alone. They do not constrain the fitted peak position.",
             size=10.3, color=gray)
    fig.text(.037, .031, "Pirozzoli (2024), JFM 989 A5, compared with the Sapienza DNS database. These intervals measure plotting resolution.",
             size=9.7, color=gray)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
