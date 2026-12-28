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
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.5),
                             gridspec_kw={"width_ratios": [1., 1.04]})
    fig.subplots_adjust(left=.07, right=.955, top=.71, bottom=.245, wspace=.33)
    fig.text(.045, .905, r"Which uncertainty fits the pipe-flow data at $y^+=200$?",
             size=18, weight="bold")
    fig.text(.045, .827, "Two checks on the slope B in Table 2, followed by an illustration of error propagation.",
             size=11.5, color=gray)
    for ax in axes:
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)
    a, b = axes
    a.grid(axis="x", color=grid)
    a.set_title("Absolute standard error of B", loc="left", pad=11)
    q = next(r for r in read("arithmetic") if r["y"] == "200" and r["term"] == "B" and r["units"] == "0.5")
    p = next(r for r in read("marker_bounds") if r["y"] == "200" and r["design"] == "table1")
    for j, (label, left, right, color) in enumerate([
            ("Implied by 1.51%", float(q["se_if_percent_low"]), float(q["se_if_percent_high"]), rust),
            ("Fig. 6 markers", float(p["se_B_min"]), float(p["se_B_max"]), sea),
            ("Printed SE", .7285, .7295, navy)]):
        h = 3-j
        a.plot([left, right], [h, h], color=color, lw=6, solid_capstyle="round")
        a.text(.437, h+.28, label, color=color, size=10.8, weight="bold")
        a.text(.779, h+.28, f"{left:.4f} to {right:.4f}", color=color, ha="right", size=10.5)
    a.set(xlim=(.43, .79), ylim=(.52, 3.7), yticks=[], xticks=[.45, .50, .55, .60, .65, .70, .75])
    a.set_xlabel("SE(B) (dimensionless)", labelpad=9)
    b.set_title("Standard error of fitted mean", loc="left", pad=11)
    b.grid(axis="y", color=grid)
    prop = [r for r in read("propagation") if r["y"] == "200"]
    rx = np.array([float(r["Re_tau"]) for r in prop])
    for key, style, col, label in [("se_independent", "--", rust, "Omit covariance"),
                                   ("se_joint", "-", sea, "Include covariance")]:
        y = np.array([float(r[key]) for r in prop])
        b.semilogx(rx, y, linestyle=style, marker="o", lw=2.1, color=col)
        b.text(2.1e5, .236 if key == "se_independent" else .063,
               label, color=col, ha="center", size=10.5, weight="bold")
    b.set(ylim=(.025, .262), xlim=(1e4, 1.25e6), yticks=[.05, .10, .15, .20, .25])
    b.minorticks_off()
    b.set_xlabel(r"Friction Reynolds number  $Re_\tau$", labelpad=5)
    fig.text(.045, .058, r"Equal-weight fit of $V=A-B\,Re_\tau^{-0.18}$ to six cases. Marker bounds allow rounding. Neither panel estimates DNS sampling error.",
             color=gray, size=9.8)
    fig.savefig(path, dpi=158, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
