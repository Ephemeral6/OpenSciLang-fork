"""Scale comparison from the derived data, with no original profiles."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

navy, teal, ochre, rust, gray = "#172b46", "#007568", "#9c620f", "#b14222", "#576b81"


def main(folder, dest):
    def read(n):
        with (folder/(n+".csv")).open() as f:
            return list(csv.DictReader(f))
    scale = {(v["case"], v["family"]): v for v in read("scale")}
    anchor = {v["case"]: v for v in read("anchors")}
    edge = {(v["case"], v["family"]): v for v in read("edges")}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.6,
                         "text.color": navy, "xtick.color": gray, "ytick.color": navy,
                         "axes.labelcolor": navy, "axes.titleweight": "bold",
                         "axes.titlecolor": navy})
    fig, axes = plt.subplots(2, 1, figsize=(9.55, 7.6))
    fig.subplots_adjust(top=.81, left=.288, right=.96, bottom=.14, hspace=.58)
    fig.text(.04, .938, "Same ratio, different starting scale", weight="bold", size=19)
    fig.text(.04, .897, "Reconstructing the friction Reynolds number from wall distances in the pipe DNS files.",
             size=11.1, color=gray)
    for ax, k, limits, ticks in zip(axes, ["C", "F"], [(1131.26, 1133.24), (6004., 6028.6)],
                                    [np.arange(1131.5, 1133.2, .5), np.arange(6005, 6026, 5)]):
        def point(f):
            return float(scale[k, f]["inferred"])
        labels = ["Summary", "Profile grid", "Ratio × summary", "Ratio × profile grid",
                  "Budget grid", "Budget header"]
        z = [float(scale[k, "profile"]["Re_global"]), point("profile"),
             float(anchor[k]["global_anchor"]), float(anchor[k]["profile_anchor"]),
             point("budget"), float(anchor[k]["header"])]
        ax.set_title(f"Case {k}", loc="left", pad=11)
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        ax.ticklabel_format(axis="x", useOffset=False, style="plain")
        ax.set_yticks(range(6), labels)
        ax.set_ylim(5.5, -.5)
        ax.tick_params(axis="both", length=0, pad=8)
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", color="#dee6ea", lw=.9)
        ax.axvspan(z[-1]-.05, z[-1]+.05, color="#d0ede6", zorder=0)
        ax.axvline(z[-1], lw=.82, color=teal, ls="--", alpha=.75)
        for y, (value, color, marker) in enumerate(zip(z,
                [navy, ochre, rust, teal, teal, navy], ["s", "s", "X", "o", "o", "D"])):
            if y in (1, 4):
                row = edge[k, "profile" if y == 1 else "budget"]
                ax.plot([float(row["lower"]), float(row["upper"])], [y, y], c=color,
                        lw=1.6, marker="|", ms=8, zorder=2)
            ax.plot(value, y, marker=marker, ms=7, c=color, zorder=3)
            ax.annotate(f"{value:.3f}" if y < 5 else f"{value:.1f}", (value, y),
                        xytext=(10, 0), textcoords="offset points", va="center",
                        weight="bold", color=color, size=10)
    fig.text(.04, .051, "Ratio = median budget y⁺ / profile y⁺ at paired radial cells. Short bars use only the last three coordinates.",
             color=gray, size=10)
    fig.text(.04, .023, "The vertical band spans ±0.05 around the printed budget header. These are numerical checks on the files.",
             color=gray, size=10)
    fig.savefig(dest, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
