"""Optional binary64 cross-check, no verifier imports.
Python 3.12, NumPy 2.5.5, SciPy 1.18.1. The results are not interval bounds.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import itertools
import math

import numpy as np
from scipy.spatial import ConvexHull

if not __debug__:
    raise RuntimeError("Run without -O")

gold = (1 + 5**0.5) / 2
X = [[1, i, j] for i, j in itertools.product([1, -1], repeat=2)]
X.extend(np.roll([0, gold - 1, s * gold], i) for s in [1, -1] for i in range(3))
Y = [np.roll([0, gold, s], i) for s in [1, -1] for i in range(3)]
a = math.acos(math.sqrt((7 + 3 * math.sqrt(5)) / 16))
b = math.acos((1 + 3 * math.sqrt(5)) / 8)
f = math.pi / 5
ac = np.array([a, b, f])


def zonotope(lens):
    lines = np.array(X + Y)
    lines = lines / np.linalg.norm(lines, axis=1)[:, None] * np.array(lens)[:, None]
    signs = np.array(list(itertools.product([-0.5, 0.5], repeat=len(lines))))
    allpts = signs @ lines
    hull = ConvexHull(allpts)
    vp, sp = hull.volume, hull.area
    tri = hull.simplices
    # Omit coplanar diagonals by matching adjacent triangle normals.
    out = hull.equations[:, :3]
    groups = [[] for _ in ac]
    angles = []
    for i, row in enumerate(hull.neighbors):
        for j in row:
            if j <= i:
                continue
            x = float(out[i] @ out[j])
            if x > 1 - 1e-12:
                continue
            angle = math.acos(x)
            k = np.argmin(abs(ac - angle))
            angles.append(abs(ac[k] - angle))
            u, v = set(tri[i]).intersection(set(tri[j]))
            groups[k].append(np.linalg.norm(allpts[u] - allpts[v]) * vp ** (-1 / 3))
    assert list(map(len, groups)) == [120, 60, 10 * sum(x > 0 for x in lens[10:])]
    L = sum(lens[:10]) / 10 * vp ** (-1 / 3)
    M = sum(lens[10:]) / 6 * vp ** (-1 / 3)
    assert np.allclose(list(map(sum, groups)), [120 * L, 60 * L, 60 * M], atol=1e-9, rtol=1e-9)
    assert max(angles) < 1e-9
    print(
        "vertices",
        len(hull.vertices),
        "edges",
        list(map(len, groups)),
        "F",
        sum(map(len, groups)) + 2 - len(hull.vertices),
        "max gap error",
        max(angles),
    )
    return sp * vp ** (-2 / 3), L, M


def tangential(angles):
    # Solve pairs of supporting line equations instead of using half angles.
    u = np.cumsum(np.pi - np.array(angles))
    n = np.array([np.cos(u), np.sin(u)]).T
    verts = np.array([np.linalg.solve([n[i - 1], n[i]], [1, 1]) for i in range(len(u))])
    assert np.max(verts @ n.T) < 1 + 1e-11
    b = ConvexHull(verts)
    assert len(b.vertices) == len(angles)
    return b.area / np.sqrt(b.volume)


if __name__ == "__main__":
    S, l, m = zonotope([40] * 10 + [9] * 6)
    C = 2 * a
    D = a + b
    E = (np.pi + b) / 2
    p = tangential([C, D, E])
    q = tangential([np.pi - C + f, np.pi - D + f, np.pi - D + f] * 30)
    print("S,l,m,p,q", S, l, m, p, q)
    for N, expect in [(16325, 5.0393026583345), (16326, 5.0392987113285)]:
        H = N * (40 * l + 80 / 3 * m)
        J = 2 * N * m / 3
        avg = (N * S + p * np.sqrt(H) + q * np.sqrt(J) + 2 / H + 2 / J) / (N + 2)
        print("mean", N + 2, avg)
        assert abs(avg - expect) < 2e-12
    for xl, yl in [
        (list(range(10, 20)), [3, 0, 4, 0, 0, 5]),
        ([1] * 10, [0] * 6),
        ([1] * 10, [4] * 6),
    ]:
        print("variants", zonotope(xl + yl))
