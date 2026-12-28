"""Contrast orbit predictions in time with triangulated coordinates."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from space import PC, propagate, sky


def main(out, dest):
    def read(s):
        with (out/(s+".csv")).open() as f:
            return list(csv.DictReader(f))
    models = {}
    for r in read("states"):
        if r["model"] in ("C1", "C1_V_reversed"):
            models[r["model"]] = np.r_[[PC*float(r[k+"_pc"]) for k in "XYZ"],
                                       [float(r[k+"_kms"]) for k in "UVW"],
                                       float(r["mass_eff"])]
    def signals(x):
        y = sky(x)
        return -y[:, 0], y[:, 1], x[:, 1]
    data = read("triangulated")
    x = np.array([[float(r[k+"_kau"]) for k in "XYZ"] for r in data])
    time = np.array([float(r["t_kyr"]) for r in data])
    t = np.arange(401.)
    navy, blue, orange, grid = "#152f4c", "#006d82", "#b64b1b", "#dfe7ed"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5,
                         "text.color": navy, "xtick.color": navy, "ytick.color": navy,
                         "axes.labelcolor": navy, "axes.titleweight": "bold",
                         "axes.titlecolor": navy})
    fig, a = plt.subplots(3, 1, sharex=True, figsize=(9.6, 8.8))
    fig.subplots_adjust(left=.15, right=.965, top=.79, bottom=.115, hspace=.21)
    fig.text(.06, .941, "Proxima  /  Reversing one component of velocity",
             size=18, weight="bold")
    fig.text(.06, .902, "The two paths start at the same point and have the same speed, mass and period.",
             size=11)
    for ax, y, label in zip(a, signals(x), ["West offset\n(degrees)", "North offset\n(degrees)",
                                          "Galactic Y\n(1,000 au)"]):
        ax.spines[:].set_visible(False)
        ax.grid(color=grid, lw=.8)
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
        ax.axhline(0, color="#aec0ca", lw=1)
        ax.scatter(time, y, marker="o", s=37, edgecolor=navy, fc="white", lw=1.45,
                   zorder=4, label="From Figs. 1 and 2")
        ax.set_ylabel(label, rotation=0, ha="right", va="center", labelpad=12)
        ax.margins(y=.16)
    for key, col, ls, label in [("C1", blue, "-", "V = −0.17257 km/s"),
                                 ("C1_V_reversed", orange, "--", "V = +0.17257 km/s")]:
        for ax, y in zip(a, signals(propagate(models[key], t)[0])):
            ax.plot(t, y, color=col, ls=ls, lw=2.35, label=label)
    a[0].legend(loc="lower center", bbox_to_anchor=(.49, 1.08), ncol=3, frameon=False,
                handlelength=2.35, columnspacing=2.)
    a[-1].set_xticks(time)
    a[-1].set_xlim(-5, 405)
    a[-1].set_xlabel("Time from reference epoch (thousand years)", labelpad=8)
    fig.text(.06, .023, "Reconstruction of arXiv:1611.03495v3 under fixed viewing geometry. The markers represent a model trajectory.",
             size=9.5, color="#4d6279")
    fig.savefig(dest, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
