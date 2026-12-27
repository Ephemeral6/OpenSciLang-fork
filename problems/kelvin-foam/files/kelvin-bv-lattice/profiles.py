"""Exact examples for profiles.md, and optional figure. Python 3.9+.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("profile identity")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def kernel(t):
    p = t % 1
    return Q(1, 12) - p * (1 - p) / 2


def contacts(nodes, vertices, weights):
    """All nodes are unit contact points, centre 0 is in their convex hull."""
    n = len(nodes)
    ids = range(n)
    require(nodes[0] == 0 and all(t < u for t, u in zip(nodes, nodes[1:])) and nodes[-1] < 1)
    require(sum(weights) == 1 and min(weights) > 0)
    require(all(dot(v, v) == 1 for v in vertices))
    require(all(dot(weights, c) == 0 for c in zip(*vertices)))
    form = Q(0)
    D = Q(0)
    for i in ids:
        for j in ids:
            c = dot(vertices[i], vertices[j])
            D += weights[i] * weights[j] * abs(c)
            form += weights[i] * weights[j] * c * (kernel(nodes[i] - nodes[j]) - Q(1, 48))
    # w' is constant on each interval because the weighted contact vectors sum to zero.
    energy = norm = cross = Q(0)
    longest = Q(0)
    for i in ids:
        start = nodes[i]
        end = nodes[i + 1] if i + 1 < n else Q(1)
        length = end - start
        mid = (end + start) / 2
        coeff = [weights[j] * ((mid - nodes[j]) % 1 - Q(1, 2)) for j in ids]
        slope = [dot(coeff, c) for c in zip(*vertices)]
        diff = [(b - a) / length for a, b in zip(vertices[i], vertices[(i + 1) % n])]
        norm += length * dot(slope, slope)
        cross += length * dot(slope, diff)
        energy += length * dot(diff, diff)
        for v in vertices:
            longest = max(longest, 2 - 2 * dot(vertices[i], v))
    require(cross == 1 and norm == form)
    require(1 <= energy * form <= energy * D / 16 <= energy / 16)
    delta = 1 - 16 / energy
    require(longest * (1 + delta) >= 4)
    return energy


def triangle(t, p):
    x = t % 1
    return -1 + 2 * x / p if x <= p else 1 - 2 * (x - p) / (1 - p)


def alignment(p, lag):
    """Union of breakpoints, including both turns of the comparison wave."""
    a = Q(1, 2)
    nodes = sorted({Q(0), p, (a - lag) % 1, (-lag) % 1, Q(1)})
    differences = [triangle(t, p) - triangle(t + lag, a) for t in nodes]
    peak = max(map(abs, differences))
    err = sum(
        (v - u) ** 2 / (s - t)
        for u, v, t, s in zip(differences, differences[1:], nodes, nodes[1:])
    )
    return peak, err


def asymmetry(p):
    a = Q(1, 2)
    energy = contacts([Q(0), p], [(1, 0), (-1, 0)], [a, a])
    w = 1 - 2 * p
    require(energy == 4 / (p * (1 - p)) and 1 - 16 / energy == w * w)
    same_start, err0 = alignment(p, Q(0))
    centred, err1 = alignment(p, w / 4)
    require(same_start == 2 * w and centred == w == (2 - 4 * p) / 2)
    require(err0 == err1 == energy + 16 - 16 / (1 - p))
    require(err1 / energy == 2 * w - w * w)
    require(4 * (1 - w * w) / (p * (1 - p)) == 16)
    require(triangle(p + w / 4, p) - 1 == -w / (1 + w))
    require(triangle(1 - w / 4, p) + 1 == w / (1 + w))


def tests():
    pairs = triples = 0
    for m in range(2, 65):
        for j in range(1, m // 2 + 1):
            asymmetry(Q(j, m))
            pairs += 1
    for k in range(1, 11):
        asymmetry((1 - Q(1, 10**k)) / 2)
        pairs += 1
    # A non-collinear case with unequal weights, all spacings on a 24-tick clock.
    vertices = [(1, 0), (Q(-3, 5), Q(4, 5)), (Q(-3, 5), Q(-4, 5))]
    weights = [Q(3, 8), Q(5, 16), Q(5, 16)]
    for j, k in combinations_with_replacement(range(1, 23), 2):
        contacts([Q(0), Q(j, 24), Q(k + 1, 24)], vertices, weights)
        triples += 1
    print("Rational two-contact tests:", pairs)
    print("Rational three-contact tests:", triples)
    print("Algebra and constants checked. No foam mesh or continuum verification.")


def plot(path):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import font_manager
    import matplotlib.pyplot as plt
    import numpy as np

    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next(
        (
            f
            for f in (
                "Hiragino Sans GB",
                "Noto Sans CJK SC",
                "Source Han Sans SC",
                "Microsoft YaHei",
                "Heiti SC",
                "Arial Unicode MS",
            )
            if f in available
        ),
        None,
    )
    if font is None:
        raise RuntimeError("Install a Chinese font, e.g. Noto Sans CJK SC.")
    if path.exists():
        raise FileExistsError(path)
    ink, gray, grid = "#142f45", "#536a7a", "#d8e1e8"
    teal, rust = "#006c72", "#ad431f"
    plt.rcParams.update(
        {
            "font.size": 11,
            "font.family": [font, "DejaVu Sans"],
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": gray,
            "ytick.color": gray,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 5.35))
    fig.subplots_adjust(left=0.076, right=0.978, bottom=0.24, top=0.743, wspace=0.23)
    fig.text(0.04, 0.927, "长条极限中的往返曲线", fontsize=19, fontweight=600)
    fig.text(0.04, 0.854, "把去程中点对齐，最大位置误差减半。斜率误差也达到最小。", fontsize=12)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.7, color=grid)
        for k in ("top", "right", "left"):
            ax.spines[k].set_visible(False)
        ax.spines["bottom"].set_color("#a6b5bf")
        ax.tick_params(which="both", length=0, pad=6)
    for start, end in ((0.4, 0.45), (0.95, 1.0)):
        a.axvspan(start, end, color=rust, alpha=0.12)
    a.plot([0, 0.5, 1], [-1, 1, -1], lw=1.5, ls="--", color=gray, label="对称波，起点对齐")
    a.plot([0, 0.45, 0.95, 1], [-0.8, 1, -1, -0.8], lw=2.4, color=ink, label="对称波，中点对齐")
    a.plot([0, 0.4, 1], [-1, 1, -1], lw=2.7, color=rust, label=r"早转向，$p=0.40$")
    a.scatter([0.4, 0.45], [1, 1], s=48, color=[rust, ink], edgecolor="white", zorder=5)
    a.set(
        xlim=(0, 1),
        ylim=(-1.22, 1.21),
        xticks=[0, 0.2, 0.4, 0.5, 0.6, 0.8, 1],
        yticks=[-1, -0.5, 0, 0.5, 1],
        xlabel=r"周期位置  $s$",
        ylabel=r"横向位移  $\times\, M_\perp$",
    )
    a.annotate(
        "反向段",
        xy=(0.425, 0.54),
        xytext=(0.16, 0.85),
        color=rust,
        arrowprops=dict(arrowstyle="->", color=rust, connectionstyle="arc3,rad=.17"),
    )
    a.legend(
        loc="lower center", facecolor="white", edgecolor="none", framealpha=0.92, fontsize=10.5
    )
    delta = np.logspace(-8, -1, 250)
    w = np.sqrt(delta)
    b.loglog(delta, np.sqrt(2 * w - w * w), lw=2.7, color=rust)
    b.loglog(delta, w, lw=2.7, color=teal)
    b.loglog(delta, 2 * w, lw=1.5, ls="--", color=gray)
    b.set(
        xlim=(1e-8, 0.1),
        ylim=(5e-5, 1.5),
        xticks=[1e-8, 1e-6, 1e-4, 1e-2, 0.1],
        xlabel=r"相对差  $\delta=1-16/(M_\perp^2 E)$",
        ylabel="无量纲误差",
    )
    b.text(1.9e-8, 0.143, r"斜率误差   $\sim\sqrt{2}\,\delta^{1/4}$", color=rust, fontsize=11.5)
    b.text(2e-5, 0.00075, r"位置误差   $\delta^{1/2}$", color=teal, fontsize=11.5)
    fig.text(
        0.04,
        0.051,
        "左图阴影标出中点对齐后方向仍相反的区间。右图实线是最小误差，虚线是起点对齐时的位置误差。",
        fontsize=10.3,
        color=gray,
    )
    for axis in (a, b):
        for tick in axis.get_xticklabels() + axis.get_yticklabels():
            tick.set_fontfamily("DejaVu Sans")
    fig.savefig(path, dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    tests()
    if args.plot:
        plot(args.plot)
