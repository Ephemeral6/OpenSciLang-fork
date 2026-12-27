"""Paired accuracy differences from frozen counts, with no model or test calls.
CPython 3.12, NumPy 2.5.5, Matplotlib 3.11.2.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from pathlib import Path
import hashlib
import json
import runpy

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

here = Path(__file__).resolve().parent
records = (here / "results.json").read_bytes()
assert (
    hashlib.sha256(records).hexdigest()
    == "c8d08d4653bdffda5fb0327322af2fe4e4ab49c036bc8cb661f400179e0e5aa9"
)
data = json.loads(records)
assert hashlib.sha256((here / "frozen.json").read_bytes()).hexdigest() == data["frozen"]
# Import the aggregate-only routine without importing any reader or generator.
report = runpy.run_path(str(here / "summarize.py"))["report"](data["sets"])
groups = ["D1", "D2", "D4", "D8", "U1", "U2", "U4", "U8", "modern"]
ink = "#152d45"
muted = "#51647b"
fig, ax = plt.subplots(figsize=(10.0, 5.5))
fig.subplots_adjust(0.105, 0.149, 0.970, 0.84)
ax.set_xlim(-8, 16.35)
ax.set_ylim(-0.69, 8.69)
ax.set_yticks(range(8, -1, -1), groups[:-1] + ["All"])
ax.set_xticks([-6, -3, 0, 3, 6, 9, 12])
ax.xaxis.set_major_formatter(FuncFormatter(lambda x, i: f"{x:+.0f}" if x else "0"))
ax.tick_params(axis="both", length=0, labelsize=11, colors=ink, pad=8)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_axisbelow(True)
ax.grid(axis="x", color="#dbe3e8", linewidth=0.8, zorder=0)
ax.axhline(4.5, color="#c1cdd6", linewidth=0.9, zorder=1)
ax.axhspan(-0.64, 0.5, fc="#eef3f6", zorder=-1)
ax.axvline(0, color=muted, linewidth=1.05, zorder=1)
ax.set_xlabel(
    "Difference in accuracy  (percentage points)", fontsize=11, color=muted, labelpad=8
)
for number, c, marker, lbl in [
    ("1", "#887346", "s", "Set 1  ·  development"),
    ("2", "#086380", "o", "Set 2  ·  held out"),
]:
    for i, g in enumerate(groups):
        cell = report[number][g]["groups"]["all"]
        x, lo, hi = cell["pp"], cell["lo"], cell["hi"]
        y = 8 - i + (0.154 if number == "1" else -0.154)
        ax.plot([lo, hi], [y, y], color=c, linewidth=1.45, solid_capstyle="round")
        ax.plot(
            x,
            y,
            marker=marker,
            ms=6.2,
            markerfacecolor=("white" if number == "1" else c),
            markeredgewidth=1.4,
            markeredgecolor=c,
            lw=0,
            label=lbl if i == 0 else None,
            zorder=3,
        )
        if number == "2":
            ax.text(
                16.1,
                8 - i,
                f"{x:+.2f}",
                va="center",
                ha="right",
                color=c,
                fontsize=10.5,
                weight="bold" if g == "modern" else "normal",
                fontfamily="DejaVu Sans Mono",
            )
ax.legend(
    loc="lower left",
    ncol=2,
    bbox_to_anchor=(-0.10, 1.025),
    borderaxespad=0,
    frameon=False,
    fontsize=11,
    labelcolor=ink,
)
ax.text(
    16.1,
    9.21,
    "Set 2",
    color="#086380",
    fontsize=11,
    va="center",
    ha="right",
    weight="bold",
)
fig.savefig(here / "gains.png", dpi=180, facecolor="white")
