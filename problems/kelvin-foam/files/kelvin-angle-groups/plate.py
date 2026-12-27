"""Projected polyhedron and prism bases in plate.png, redrawn from coordinates.
Python 3.12, SciPy 1.18.1, NumPy 2.5.5, Matplotlib 3.11.2.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from itertools import product
from pathlib import Path
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import ConvexHull

ink, subtle = "#162f49", "#476079"
palette = dict(
    A="#166586",
    B="#c15b25",
    F="#793a8f",
    C="#166586",
    D="#c15b25",
    E="#38806c",
    U="#166586",
    V="#c15b25",
)
pi = math.pi
a = math.acos(math.sqrt((7 + 3 * math.sqrt(5)) / 16))
b = pi / 3 - 2 * a
f = pi / 5
C, D, E = 2 * a, a + b, (pi + b) / 2
U, V = pi - C + f, pi - D + f
angles = dict(C=C, D=D, E=E, U=U, V=V)
plt.rcParams.update({"mathtext.fontset": "dejavusans", "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(figsize=(12, 5.9), layout=None)
fig.subplots_adjust(0, 0, 1, 1)
ax.set(xlim=(0, 12), ylim=(0, 5.9), aspect="equal")
ax.axis("off")


def label(x, y, txt, fs=12, color=ink):
    ax.text(x, y, txt, fontsize=fs, va="center", ha="center", color=color, zorder=8)


def line(x, y, c=ink, lw=1, style="-", z=3):
    ax.plot(
        x, y, color=c, linewidth=lw, linestyle=style, solid_capstyle="round", zorder=z
    )


def norm(u):
    return u / np.linalg.norm(u)


def polyhedron(center, radius):
    phi = (1 + math.sqrt(5)) / 2
    lines = [[1, i, j] for i, j in product([-1, 1], repeat=2)]
    for u, v in [(1 / phi, phi), (phi, 1)]:
        lines.extend(np.roll([0, u, s * v], i) for i, s in product(range(3), [-1, 1]))
    dirs = np.array([norm(d) for d in lines])
    data = np.array(list(product([-0.5, 0.5], repeat=16))) @ (
        dirs * np.array([40] * 10 + [9] * 6)[:, None]
    )
    hull = ConvexHull(data)
    out = hull.equations[:, :3]
    eye = norm(np.array([2.4, 3.4, 1.37]))
    e1 = norm(np.cross([0, 0, 1], eye))
    e2 = np.cross(eye, e1)
    pts = data @ np.stack([e1, e2], axis=1)
    pts = center + radius * pts / np.linalg.norm(pts, axis=1).max()
    light = norm(eye + 0.8 * e2 - 0.54 * e1)
    front = out @ eye > 0
    # Only exposed triangles are drawn. Stroke each true edge once.
    for j, ids in enumerate(hull.simplices):
        if not front[j]:
            continue
        shade = (1 + out[j] @ light) / 2
        color = shade * np.array([0.965, 0.982, 0.963]) + (1 - shade) * np.array(
            [0.465, 0.605, 0.685]
        )
        ax.fill(*pts[ids].T, color=color, linewidth=0.5, zorder=1)
    counts = dict(A=0, B=0, F=0)
    for i, row in enumerate(hull.neighbors):
        for j in row:
            dot = out[i] @ out[j]
            if i >= j or dot > 1 - 1e-12:
                continue
            theta = np.arccos(dot)
            k = "ABF"[np.argmin(np.abs([theta - a, theta - b, theta - f]))]
            counts[k] += 1
            if not (front[i] or front[j]):
                continue
            edge = list(set(hull.simplices[i]) & set(hull.simplices[j]))
            line(*pts[edge].T, palette[k], 2.2 if k == "F" else 1.35)
    assert counts == dict(A=120, B=60, F=60)


def base(seq, center, radius, turn):
    normal = turn + np.cumsum([pi - angles[c] for c in seq])
    cols = np.stack([np.cos(normal), np.sin(normal)], axis=1)
    v = np.array(
        [np.linalg.solve([cols[i - 1], cols[i]], [1, 1]) for i in range(len(seq))]
    )
    assert np.max(v @ cols.T) < 1 + 1e-12
    scale = radius * 2 / max(np.ptp(v, axis=0))
    origin = center - (v.max(axis=0) + v.min(axis=0)) * scale / 2
    pts = origin + v * scale
    ax.fill(*pts.T, fc="#f1f6fa", ec=ink, lw=1.3, zorder=2)
    ax.add_patch(
        plt.Circle(
            origin, scale, fc="none", ec="#7892a6", ls=(0, (3, 3)), lw=0.95, zorder=3
        )
    )
    for (x, y), k in zip(pts, seq):
        size = 53 if len(seq) == 3 else (18 if k == "U" else 6)
        ax.scatter(x, y, s=size, c=palette[k], zorder=5, linewidths=0)
        if len(seq) == 3:
            dx, dy = 0.21 * norm([x - origin[0], y - origin[1]])
            label(x + dx, y + dy, "$" + k + "$", 14, palette[k])


centers = [2.08, 6.07, 9.96]
for x in [4.14, 8.0]:
    line([x, x], [1.24, 5.62], "#d5e0e7", 0.9)
for x, lab in zip(
    centers,
    [
        r"$16\,326\ \times\ P(40{:}9)$",
        r"$1\ \times\ (C,D,E)$",
        r"$1\ \times\ (U,V,V)^{30}$",
    ],
):
    label(x, 5.49, lab, 15)
polyhedron(np.array([centers[0], 3.49]), 1.545)
base("CDE", np.array([centers[1], 3.55]), 1.48, 0)
base("UVV" * 30, np.array([centers[2], 3.50]), 1.48, 0.1)
for x, k, s in [
    (1.02, "A", "120A"),
    (2.08, "B", "60B"),
    (3.10, "F", "60F"),
    (9.25, "U", "30U"),
    (10.68, "V", "60V"),
]:
    label(x, 1.54, "$" + s + "$", 13, palette[k])
label(centers[1], 1.54, r"$C+D+E=\pi$", 13)
line([0.28, 11.72], [1.10, 1.10], "#b6cbd6", 1)
for x, eq in [
    (1.18, "2A+C"),
    (3.56, "A+B+D"),
    (5.99, "B+2E"),
    (8.36, "F+C+U"),
    (10.77, "F+D+V"),
]:
    label(x, 0.55, "$" + eq + r"=2\pi$", 12)
fig.savefig(Path(__file__).with_name("plate.png"), dpi=168, facecolor="white")
