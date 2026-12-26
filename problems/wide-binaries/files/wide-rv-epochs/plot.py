"""Plot the public aggregate amplitude curves. Matplotlib 3.11.2.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
INK, MUTED = "#172e44", "#50667a"
FIRST, PAIR = "#9e3822", "#006c73"


def read(name):
    with (HERE / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return [x for x in csv.DictReader(f) if x["row1"] == "1641997"]


def plot(out):
    profiles = read("profiles")
    minima = {x["test"]: x for x in read("amplitudes")}
    plt.rcParams.update(
        {
            "font.size": 11,
            "font.family": "DejaVu Sans",
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.65))
    fig.subplots_adjust(left=0.073, right=0.975, bottom=0.166, top=0.765, wspace=0.155)
    fig.text(0.02, 0.91, "Gaia DR4   /   Row 1641997", fontsize=16, weight="bold")
    fig.text(
        0.02, 0.838, "Minimum error multiplier for consistent radial velocities", fontsize=12
    )
    for i, ax in enumerate(axes):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dde4e9", lw=0.7)
        ax.tick_params(length=0, pad=6)
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.spines["bottom"].set_color("#a7b6bf")
        ax.axvline(1, lw=1, ls="--", color="#91a1ab")
        ax.set_xlabel(r"SB1 amplitude multiplier  $\alpha$", labelpad=9)
        ax.set_xlim((0, 2) if i == 0 else (0.75, 1.45))
        ax.set_ylim((0, 19) if i == 0 else (2.25, 6.25))
        ax.set_xticks([0, 0.5, 1, 1.5, 2] if i == 0 else [0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4])
        ax.set_yticks([0, 3, 6, 9, 12, 15, 18] if i == 0 else [2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6])
        for key, label, color in [
            ("first", "First star (38 or 32)", FIRST),
            ("paired", "Difference (32)", PAIR),
        ]:
            pts = [(float(t["alpha"]), float(t["k"])) for t in profiles if t["test"] == key]
            ax.plot(*zip(*pts), color=color, lw=2.55, solid_capstyle="round", label=label)
            row = minima[key]
            x, y = float(row["alpha_min"]), float(row["k_min"])
            ax.scatter([x], [y], s=52, color=color, edgecolor="white", zorder=4)
            if i:
                side = (8, 10) if key == "first" else (8, -12)
                ax.annotate(
                    f"{y:.3f}",
                    (x, y),
                    xytext=side,
                    textcoords="offset points",
                    fontsize=11,
                    color=color,
                    weight="bold",
                )
    axes[0].set_ylabel(r"Required $k$", labelpad=5)
    axes[0].axvspan(0.75, 1.45, color="#f0f3f6", zorder=-3)
    axes[0].text(1.10, 16.2, "Detail at right", color=MUTED, fontsize=10, ha="center")
    l, r = [float(minima["paired"][s]) for s in ("low3", "high3")]
    axes[1].axhline(3, color=MUTED, lw=1, ls=(0, (4, 3)))
    axes[1].plot([l, r], [3, 3], color=PAIR, lw=4, marker="|", ms=13, mew=1.5)
    axes[1].text(
        (l + r) / 2,
        3.16,
        f"Allowed at k = 3   [{l:.3f}, {r:.3f}]",
        ha="center",
        color=PAIR,
        fontsize=10,
        weight="bold",
    )
    axes[0].legend(
        loc="upper right",
        bbox_to_anchor=(2.21, 1.27),
        ncol=2,
        frameon=False,
        columnspacing=1.4,
        fontsize=11,
    )
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) != 2 or Path(sys.argv[1]).exists():
        raise SystemExit("plot.py new-path.png")
    plot(sys.argv[1])
