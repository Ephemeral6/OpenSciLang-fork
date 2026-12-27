"""Build ice-I crystallites of a given stacking, shape and size, with hydrogens that obey the ice rules.

  python build.py N POLY SHAPE K SEED OUTDIR

POLY: ih (stacking AB), ic (ABC), isd (ABCB, alternating hexagonal and cubic layers).
SHAPE: sphere, prism (hexagonal prism, height = width), plate (hexagonal prism, height = 0.4 width).
The stacking axis is z. Writes K files OUTDIR/POLY-SHAPE-nN-hK.xyz (rigid TIP4P geometry) that differ only in the
hydrogens, and prints the number of hydrogen-bond edges and broken bonds (4N - 2E) of the oxygen network.
"""
import math, sys
from pathlib import Path
import numpy as np

D = 2.75                       # O-O distance of the ideal lattice, angstrom
A = D * math.sqrt(8 / 3)       # in-plane lattice constant
LAYER = 4 * D / 3              # distance between bilayers
OH, HALF = 0.9572, math.radians(104.52) / 2
SEQ = {"ih": "AB", "ic": "ABC", "isd": "ABCB"}
ASPECT = {"sphere": None, "prism": 1.0, "plate": 0.4}


def lattice(seq, layers, m):
    a1, a2 = np.array([A, 0, 0]), np.array([A / 2, A * math.sqrt(3) / 2, 0])
    off = {"A": 0 * a1, "B": (a1 + a2) / 3, "C": 2 * (a1 + a2) / 3}
    pts = []
    for k in range(-layers, layers):
        s = off[seq[k % len(seq)]]
        for i in range(-m, m + 1):
            for j in range(-m, m + 1):
                p = i * a1 + j * a2 + s
                pts.append(p + [0, 0, k * LAYER])
                pts.append(p + [0, 0, k * LAYER + D])
    return np.array(pts)


def hexnorm(x, y):
    return np.max([np.abs(x * math.cos(t) + y * math.sin(t)) for t in np.radians([30, 90, 150])], axis=0)


def metric(p, shape):
    x, y, z = p[:, 0], p[:, 1], p[:, 2]
    if shape == "sphere":
        return np.sqrt(x * x + y * y + z * z)
    return np.maximum(hexnorm(x, y), np.abs(z) / ASPECT[shape])


def edges_of(p):
    d = np.linalg.norm(p[:, None] - p[None], axis=2)
    i, j = np.nonzero(np.triu(d < 1.1 * D, 1))
    return list(zip(i.tolist(), j.tolist()))


def carve(seq, shape, n):
    """Choose the centre (scanned over one period of the lattice) that gives the most bonds and no molecule with fewer than 2."""
    pts = lattice(seq, 10, 14)
    period = len(seq) * LAYER
    best = None
    for fx in np.arange(6) / 6:
        for fy in np.arange(6) / 6:
            for fz in np.arange(0, period, D / 3):
                c = np.array([fx * A + fy * A / 2, fy * A * math.sqrt(3) / 2, fz])
                q = pts - c
                cand = q[np.argsort(metric(q, shape), kind="stable")[:2 * n]]
                d = np.linalg.norm(cand[:, None] - cand[None], axis=2)
                near = (d < 1.1 * D) & (d > 0.1)
                take = np.zeros(len(cand), bool)
                take[:n] = True
                for _ in range(n):  # replace a molecule with fewer than 2 bonds by the next candidate with at least 2
                    deg = (near & take).sum(1)
                    weak = np.nonzero(take & (deg < 2))[0]
                    if len(weak) == 0:
                        break
                    take[weak[-1]] = False
                    deg = (near & take).sum(1)
                    nxt = np.nonzero(~take & (deg >= 2))[0]
                    if len(nxt) == 0:
                        break
                    take[nxt[0]] = True
                if take.sum() != n:
                    continue
                sel = cand[take]
                adj = near[np.ix_(take, take)]
                deg = adj.sum(1)
                score = (adj.sum() // 2, -float(metric(sel, shape).sum()))
                if deg.min() >= 2 and (best is None or score > best[0]):
                    best = (score, sel - sel.mean(0))
    return best[1]


def orient(n, edges, rng):
    """Direct each edge (donor -> acceptor) so that every molecule donates and accepts at most 2."""
    e = [(a, b) if rng.random() < 0.5 else (b, a) for a, b in edges]
    out, inn = [0] * n, [0] * n
    at = [[] for _ in range(n)]
    for k, (a, b) in enumerate(e):
        out[a] += 1
        inn[b] += 1
        at[a].append(k)
        at[b].append(k)
    for _ in range(2000000):
        bad = [u for u in range(n) if out[u] > 2 or inn[u] > 2]
        if not bad:
            return e
        u = bad[rng.integers(len(bad))]
        ks = [k for k in at[u] if (e[k][0] == u if out[u] > 2 else e[k][1] == u)]
        k = ks[rng.integers(len(ks))]
        a, b = e[k]
        out[a] -= 1; inn[b] -= 1; out[b] += 1; inn[a] += 1
        e[k] = (b, a)
    raise SystemExit("no orientation found")


def missing(us):
    """Free tetrahedral directions at a molecule whose bonds point along the unit vectors us."""
    if len(us) == 3:
        return [-sum(us) / np.linalg.norm(sum(us))]
    u1, u2 = us
    nrm = np.cross(u1, u2)
    nrm /= np.linalg.norm(nrm)
    h = -(u1 + u2) / 2
    s = math.sqrt(max(0.0, 1 - h @ h))
    return [h + s * nrm, h - s * nrm]


def molecule(o, a, b):
    z = (a + b) / np.linalg.norm(a + b)
    x = a - b
    x = x - z * (x @ z)
    x /= np.linalg.norm(x)
    c, s = OH * math.cos(HALF), OH * math.sin(HALF)
    return [o, o + c * z + s * x, o + c * z - s * x]


def hydrogens(p, edges, rng):
    n = len(p)
    e = orient(n, edges, rng)
    nb = [[] for _ in range(n)]
    don = [[] for _ in range(n)]
    for a, b in e:
        u = (p[b] - p[a]) / np.linalg.norm(p[b] - p[a])
        nb[a].append(u)
        nb[b].append(-u)
        don[a].append(u)
    mols = []
    for i in range(n):
        ds = list(don[i])
        if len(ds) < 2:
            free = missing(nb[i]) if len(nb[i]) < 4 else []
            rng.shuffle(free)
            ds += free[:2 - len(ds)]
        mols.append(molecule(p[i], ds[0], ds[1]))
    return mols, n * 2 - len(e)


def main():
    n, poly, shape, k, seed, out = int(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), Path(sys.argv[6])
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    p = carve(SEQ[poly], shape, n)
    edges = edges_of(p)
    deg = np.bincount(np.array(edges).ravel(), minlength=n)
    print(f"{poly} {shape} n={n} edges={len(edges)} broken={4 * n - 2 * len(edges)} degree2={int((deg == 2).sum())} degree3={int((deg == 3).sum())} degree4={int((deg == 4).sum())} layers={len(np.unique(np.round(p[:, 2] / (D / 3))))}")
    for h in range(k):
        mols, dangling = hydrogens(p, edges, rng)
        rows = [f"{s} {x:.10f} {y:.10f} {z:.10f}" for m in mols for s, (x, y, z) in zip("OHH", m)]
        Path(out, f"{poly}-{shape}-n{n}-h{h}.xyz").write_text("\n".join([str(3 * n), f"model=tip4p n={n} {poly} {shape} built by build.py seed={seed} h={h}"] + rows) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
