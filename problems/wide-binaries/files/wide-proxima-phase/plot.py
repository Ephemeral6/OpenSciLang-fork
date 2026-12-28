"""Summary plot based on the recomputed quantities, no paper graphics."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

navy, slate, teal, rust, grid = "#172c46", "#57708a", "#007966", "#bc4a1c", "#e1e9ed"


def main(folder, path):
    def read(name):
        with (folder/(name+".csv")).open() as f:
            return list(csv.DictReader(f))
    def width(de, key):
        return float(next(v["span"] for v in read("joint")
                          if v["extreme"] == key and float(v["de"]) == de))
    def case(i, key):
        return next(v for v in read("means") if float(v["rho"]) == i and v["variable"] == key)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5,
                         "text.color": navy, "xtick.color": slate, "ytick.color": navy,
                         "axes.labelcolor": navy, "axes.titleweight": "bold",
                         "axes.titlecolor": navy})
    fig, (a, b) = plt.subplots(2, 1, figsize=(10, 7.45))
    fig.subplots_adjust(hspace=.70, left=.265, right=.935, top=.827, bottom=.125)
    fig.text(.04, .949, "Proxima  /  How wide is the orbital phase interval?",
             fontsize=18, weight="bold")
    fig.text(.04, .903, "Each width is the difference between the 84th and 16th percentiles of true anomaly.",
             color=slate, fontsize=11)
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", color=grid, lw=.85)
        ax.tick_params(axis="both", length=0, pad=7)
        ax.set_axisbelow(True)
        ax.set_xlim(7.2, 31.8)
        ax.xaxis.set_major_locator(MultipleLocator(5))
    a.set_title("A    Bounds from the two histograms  ·  all pairings allowed", loc="left", pad=12)
    a.set_yticks([3, 2, 1, 0], ["Original bins", "±0.005  /  ±0.5°", "±0.010  /  ±1.0°", "Later estimate"])
    for y, de in [(3, 0.), (2, .005), (1, .01)]:
        l, r = width(de, "narrowest"), width(de, "widest")
        a.plot([l, r], [y, y], color=teal, lw=3, marker="|", markersize=13, mew=2)
        a.text(l-.4, y, f"{l:.2f}", ha="right", va="center", weight="bold", color=teal)
        a.text(r+.4, y, f"{r:.2f}", ha="left", va="center", weight="bold", color=teal)
    a.axvline(25.9, lw=1.2, color=rust, ls="--", alpha=.7)
    a.plot(25.9, 0, "D", ms=7, color=rust)
    a.text(26.5, 0, "25.90°", va="center", weight="bold", color=rust)
    a.set_ylim(-.4, 3.4)
    a.set_xlabel("Interval width (degrees)")
    b.set_title("B    Gaussian input experiment  ·  16 replicates of 100,000", loc="left", pad=12)
    keys = ["nu", "perm_e", "perm_T", "perm_P"]
    b.set_yticks(range(4), ["Keep each orbit", "Shuffle eccentricity", "Shuffle time to peri.", "Shuffle period"])
    for j, key in enumerate(keys):
        for rho, off, color in [(0., -.13, navy), (.8, .13, rust)]:
            v = case(rho, key)
            l, r, m = [float(v[x]) for x in ("min_width", "max_width", "width")]
            b.plot([l, r], [j+off]*2, lw=2.2, c=color)
            b.plot(m, j+off, "o" if not rho else "s", color=color, ms=5.5)
            b.text(m+.6, j+off, f"{m:.2f}", color=color, va="center", size=9.2, weight="bold")
    b.set_ylim(3.5, -.55)
    b.set_xlabel("Mean width and replicate range (degrees)")
    fig.text(.04, .033, "●  Independent draws", color=navy, weight="bold")
    fig.text(.306, .033, "■  Stationary AR(1), ρ = 0.8", color=rust, weight="bold")
    fig.text(.647, .033, "Top panel assumes E is eccentric anomaly.", color=slate, ha="left", fontsize=9.2)
    fig.savefig(path, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
