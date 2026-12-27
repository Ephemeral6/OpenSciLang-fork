"""Independent floating-point probes of the global comparison.
Python 3.12, NumPy 2.5.5, SciPy 1.18.1. These are diagnostics only.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import itertools
import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.spatial import ConvexHull

if not __debug__:
    raise RuntimeError("Run without -O")

phi = (1 + np.sqrt(5)) / 2
lines = [[1, i, j] for i, j in itertools.product([-1, 1], repeat=2)]
for a, b in [(1 / phi, phi), (phi, 1)]:
    for i, s in itertools.product(range(3), (-1, 1)):
        lines.append(np.roll([0, a, s * b], i))
lines = np.asarray(lines)
lines /= np.sqrt((lines * lines).sum(axis=1))[:, None]
dot = lines @ lines.T
D = np.zeros((16, 16, 16))
for ids in itertools.combinations(range(16), 3):
    val = abs(np.linalg.det(lines[list(ids)]))
    for perm in itertools.permutations(ids):
        D[perm] = val
K = np.sqrt(np.maximum(1 - dot**2, 0))
np.fill_diagonal(K, 0)
I = block_diag(helmert(10), helmert(6))
assert np.allclose(I @ I.T, np.eye(14))
X = np.r_[np.ones(10), np.zeros(6)]
Y = 1 - X


def least(M):
    return float(np.linalg.eigvalsh(I @ M @ I.T)[0])


def forms(t):
    W = D @ ((1 - t) * X + t * Y)
    nu = 1.012 * W[-1, -2] / K[-1, -2]
    return nu * K - 1.29 * W, 3.06 * nu * K - 6 * W


def report():
    assert least(-K) > 0.36
    cuts = [0.75, 0.80, 0.83, 0.85, 0.87, 0.91, 1.0]
    raw = min(least(forms(t)[0]) for t in [0.6, 0.75])
    diag = min(
        least(forms(t)[0] - 0.55 * np.diag(Y - X / (300 * (1 - a) ** 2)))
        for a, b in zip(cuts, cuts[1:])
        for t in [a, b]
    )
    cs = []
    for t, i, j in itertools.product([0.75, 1.0], range(10), range(10, 16)):
        z = -(1 - t) * X - 0.5 * Y
        z[i] += 10 * (1 - t)
        z[j] += 3
        cs.append(least(forms(t)[1] - 2 * (D @ z)))
    print(
        "least eigenvalues in orthonormal coordinates: -K, A, corrected A, cubic",
        *(f"{u:.9f}" for u in [least(-K), raw, diag, min(cs)]),
    )
    assert raw > 0.028 and diag > 0.001 and min(cs) > 0.30
    # Negative controls. Losing the .5 cap or using 1.29 on the whole interval fails.
    assert least(forms(1.0)[0]) < -0.1
    z = np.eye(16)[10] * 6 - Y
    assert least(forms(1.0)[1] - 2 * (D @ z)) < -1


def sample(t, x):
    w = (1 - t) * X + t * Y
    assert (
        np.all(x > 0)
        and abs(x @ X - 10 * (1 - t)) < 1e-10
        and abs(x @ Y - 6 * t) < 1e-10
    )
    u = x @ (D @ w) @ x / (w @ (D @ w) @ w)
    v = x @ (D @ x) @ x / (w @ (D @ w) @ w)
    g = x @ K @ x / (w @ K @ w)
    return g / u ** (4 / 3), g / v ** (2 / 3), 1 + 0.02 * (1 - g)


def hull(x):
    points = np.asarray(list(itertools.product([-0.5, 0.5], repeat=16))) @ (
        lines * x[:, None]
    )
    poly = ConvexHull(points)
    return poly.area / poly.volume ** (2 / 3)


if __name__ == "__main__":
    report()
    w = 0.1 * X + 0.9 * Y
    x = w + np.r_[[3.0] * 4, [-2.0] * 6, [0.0] * 6] / 50
    weak, actual, bound = sample(0.9, x)
    value = hull(x) / hull(w)
    assert weak < 1 < bound < actual and abs(actual - value) < 1e-10
    print(
        "t=.9, AF, direct, bound, hull ratio",
        *(f"{v:.12f}" for v in [weak, actual, bound, value]),
    )
    rng = np.random.default_rng(91224)
    hit = total = 0
    for t in [0.02, 0.18, 0.6, 0.75, 0.83, 0.9, 0.97, 0.999]:
        for _ in range(256):
            x = np.r_[
                10 * (1 - t) * rng.dirichlet(np.ones(10)),
                6 * t * rng.dirichlet(np.ones(6)),
            ]
            # Also test deviations in the least favorable mixed-volume eigenspace.
            z = np.r_[[3.0] * 4, [-2.0] * 6, [0.0] * 6]
            y = (1 - t) * X + t * Y + (1 - t) * rng.uniform(-0.33, 0.49) * z
            for h in [x, y]:
                weak, actual, bound = sample(t, h)
                assert actual >= bound - 1e-12
                hit += int(weak < 1 - 1e-12)
                total += 1
    assert hit > 0
    print("probes", total, "with insufficient AF bound", hit, "violations 0")
