"""Starting clusters with an ice core: N molecules cut from ice with a chosen stacking and shape.

  python gen.py STACKING SHAPE N SEED OUT.xyz

STACKING  h (ice Ih, ABAB), c (ice Ic, ABCABC) or a string of k/h letters repeated along the stacking axis
          (k = cubic step, h = hexagonal step; e.g. kkh, khh for stacking-disordered ice)
SHAPE     sphere, prolate (elongated 1.6x along the stacking axis) or oblate (flattened 0.6x)
SEED      random seed for the hydrogen arrangement (and for ties)

Oxygen positions: puckered bilayers with O-O 2.76 A and ideal tetrahedral angles. Molecules are added one at a time,
always the candidate with most neighbours (O-O < 3.1 A) already in the cluster, ties broken by the distance in the
scaled shape metric. Hydrogens: each neighbour pair gets at most one hydrogen bond, every molecule donates and
accepts at most two (random greedy orientation, the best of 400 tries by number of bonds); a molecule with fewer than
two donor bonds points its free hydrogens along empty tetrahedral directions.
"""
import math, sys
import numpy as np

D = 2.76
A = D * math.sqrt(8 / 3)            # in-plane lattice constant
OH, ANG = 0.9572, math.radians(104.52)


def stacking_positions(code, layers):
    """In-plane position index (0, 1, 2 = A, B, C) of each puckered bilayer's lower sublayer."""
    if code == "h":
        steps = "h"
    elif code == "c":
        steps = "k"
    else:
        steps = code
    pos = [0, 1]                      # sublayer sequence p0, p1 (then p1 repeated by the vertical bond)
    seq = []
    for i in range(layers):
        s = steps[i % len(steps)]
        # next distinct position: cubic step continues A->B->C, hexagonal step returns to the previous one
        prev, cur = pos[-2], pos[-1]
        nxt = (2 * cur - prev) % 3 if s == "k" else prev
        pos.append(nxt)
    return pos


def lattice(code, nxy=4, layers=8):
    a1, a2 = np.array([A, 0, 0]), np.array([A / 2, A * math.sqrt(3) / 2, 0])
    shift = [np.zeros(3), (a1 + a2) / 3, 2 * (a1 + a2) / 3]
    pos = stacking_positions(code, layers)
    pts = []
    z = 0.0
    for k in range(len(pos) - 1):
        # bilayer: lower sublayer at position pos[k], upper at pos[k+1], d/3 apart; next bilayer one bond (d) higher
        for s, dz in ((pos[k], 0.0), (pos[k + 1], D / 3)):
            for i in range(-nxy, nxy + 1):
                for j in range(-nxy, nxy + 1):
                    pts.append(i * a1 + j * a2 + shift[s] + np.array([0, 0, z + dz]))
        z += D / 3 + D
    p = np.array(pts)
    p -= p.mean(axis=0)
    return p


def cut(p, n, shape, rng):
    sc = {"sphere": (1, 1), "prolate": (1, 1.6), "oblate": (1, 0.6)}[shape]
    # centre: middle of a hexagonal cage near the origin (mean of the 12 O nearest to the origin)
    d0 = np.linalg.norm(p, axis=1)
    ctr = p[np.argsort(d0)[:12]].mean(axis=0)
    q = p - ctr
    metric = (q[:, 0] ** 2 + q[:, 1] ** 2) / sc[0] ** 2 + q[:, 2] ** 2 / sc[1] ** 2
    metric = metric + 1e-6 * rng.random(len(p))
    dist = np.linalg.norm(p[:, None] - p[None], axis=2)
    nb = (dist < 3.1) & (dist > 0.1)
    chosen = [int(np.argmin(metric))]
    inc = np.zeros(len(p), bool)
    inc[chosen[0]] = True
    cnt = nb[chosen[0]].astype(int)
    while len(chosen) < n:
        cand = np.where(~inc & (cnt > 0))[0]
        best = max(cand, key=lambda i: (cnt[i], -metric[i]))
        chosen.append(int(best))
        inc[best] = True
        cnt += nb[best]
    o = p[chosen]
    return o, nb[np.ix_(chosen, chosen)]


def orient(nb, rng, tries=400):
    n = len(nb)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if nb[i, j]]
    best, bestc = None, -1
    for _ in range(tries):
        out, inn = np.zeros(n, int), np.zeros(n, int)
        don = []
        for e in rng.permutation(len(edges)):
            i, j = edges[e]
            if rng.random() < 0.5:
                i, j = j, i
            if out[i] < 2 and inn[j] < 2:
                don.append((i, j)); out[i] += 1; inn[j] += 1
            elif out[j] < 2 and inn[i] < 2:
                don.append((j, i)); out[j] += 1; inn[i] += 1
        if len(don) > bestc:
            best, bestc = don, len(don)
    return best, bestc, len(edges)


def unit(v):
    return v / np.linalg.norm(v)


def molecule(o, a, b):
    z = unit(a + b)
    x = a - b
    x = x - z * (x @ z)
    x = unit(x) if np.linalg.norm(x) > 1e-8 else unit(np.cross(z, [1.0, 0.3, 0.1]))
    c, s = OH * math.cos(ANG / 2), OH * math.sin(ANG / 2)
    return [o, o + c * z + s * x, o + c * z - s * x]


def free_dirs(o, used, rng, k):
    """k directions roughly tetrahedral to the used ones and away from them."""
    out = []
    for _ in range(k):
        best, bv = None, -9
        for _t in range(200):
            v = unit(rng.normal(size=3))
            score = -max([v @ u for u in used + out] + [-1])
            if score > bv:
                best, bv = v, score
        out.append(best)
    return out


def main():
    code, shape, n, seed, path = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    rng = np.random.default_rng(seed)
    p = lattice(code)
    o, nb = cut(p, n, shape, rng)
    don, nh, ne = orient(nb, rng)
    mols = []
    for i in range(n):
        d = [unit(o[j] - o[i]) for (a, j) in don if a == i]
        acc = [unit(o[a] - o[i]) for (a, j) in don if j == i]
        if len(d) < 2:
            nbrs = [unit(o[j] - o[i]) for j in np.where(nb[i])[0]]
            d = d + free_dirs(o[i], nbrs + d, rng, 2 - len(d))
        mols.append(molecule(o[i], d[0], d[1]))
    deg = nb.sum(axis=1)
    with open(path, "w") as f:
        f.write(f"{3 * n}\nmodel=tip4p start stacking={code} shape={shape} seed={seed} hbonds={nh}/{ne} "
                f"O-neighbours 4:{int((deg == 4).sum())} 3:{int((deg == 3).sum())} 2:{int((deg == 2).sum())}\n")
        for m in mols:
            for el, x in zip("OHH", m):
                f.write(f"{el} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n")
    print(path, code, shape, seed, "hbonds", nh, "of", ne, "pairs")


if __name__ == "__main__":
    main()
