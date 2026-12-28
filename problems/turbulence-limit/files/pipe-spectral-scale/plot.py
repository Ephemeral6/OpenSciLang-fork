"""Plot necessary conditions for three published combinations of files."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compare import read, columns

navy, pale, teal, rust, gray = "#152d48", "#dfe8ee", "#006f67", "#b83e1d", "#526981"


def main(folder, dest):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "text.color": navy, "xtick.color": gray, "ytick.color": navy,
                         "axes.labelcolor": navy, "axes.titleweight": "bold",
                         "axes.titlecolor": navy})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 6.55), gridspec_kw={"width_ratios": [1.18, 1]})
    fig.subplots_adjust(wspace=.35, left=.106, right=.96, top=.775, bottom=.205)
    fig.text(.037, .933, "Pipe flow  /  Can these spectra and variances share the same samples?",
             fontsize=16, weight="bold")
    fig.text(.037, .88, "A negative difference means the resolved modes alone contain more power than the reported total.",
             fontsize=11, color=gray)
    labels = ["B", "C", "C_co", "C-L", "C-LL", "D", "E", "F", "G", "G_co"]
    peak = {r["map"]: r for r in read(folder/"peaks.csv")}
    a.set_title("A    Summary peak minus discrete spectral maximum", pad=16, loc="left", size=11.1)
    a.set_yticks(np.arange(len(labels)), [k.replace("_co", " (co)") for k in labels])
    a.set_xlim(-.053, .072)
    a.set_ylim(len(labels)-.45, -.55)
    a.axvspan(-.055, 0, color="#fff2ec")
    a.axvline(0, color=navy, lw=1.3)
    for j, key in enumerate(labels):
        v = float(peak[key]["table_margin"])
        color = rust if v < 0 else teal
        a.plot([0, v], [j, j], color=color, lw=2.4)
        a.plot(v, j, "o", ms=6, color=color)
        a.text(v+np.sign(v)*.0025, j, f"{v:+.4f}", color=color,
               va="center", ha="right" if v < 0 else "left", fontsize=9.2, weight="bold")
    a.set_xlabel("Variance difference in summary wall units", labelpad=11)
    b.set_title("B    Profile minus spectral sum at each cell", pad=16, loc="left", size=11.1)
    b.set_xlim(4.5, 40.)
    b.set_ylim(-.063, .046)
    b.axhspan(-.065, 0., color="#fff2ec")
    b.axhline(0, color=navy, lw=1.3)
    b.set_xticks([5, 10, 15, 20, 25, 30, 35, 40])
    b.set_xlabel("Wall distance  y⁺", labelpad=11)
    b.set_ylabel("Variance difference in map wall units", labelpad=6)
    b.set_yticks([-.06, -.04, -.02, 0, .02, .04])
    window = read(folder/"window.csv")
    for key, color, marker in [("C", teal, "o"), ("C_co", rust, "D"), ("E", navy, "s"), ("F", "#835599", "^")]:
        x, y = columns([r for r in window if r["map"] == key], "y residual")
        b.plot(x, y, color=color, lw=1.6, marker=marker, ms=3.5, label=key.replace("_co", " (co)"))
    b.legend(loc="upper center", ncol=4, frameon=False, handlelength=1.2, columnspacing=1, fontsize=9)
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", color=pale, lw=.75)
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)
    fig.text(.038, .078, "“co” uses the axial power column in the separate co-spectrum map. Both comparisons convert velocity scales.",
             color=gray)
    fig.text(.038, .039, "Different averaging windows can violate the test. Positive differences alone cannot establish agreement.",
             color=gray)
    fig.savefig(dest, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
