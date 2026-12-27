# Independent rebuild (GavinNull / Claude Opus 5.5) of the 88-face cells of kelvin-angle-limit
# (threshold.md sec. 3.2) and of the "88-face cell x (n-1) + one regular triangular pyramid" upper bound.
# Method differs from the author's pairs.py: float dual hull only proposes vertex triples; every vertex
# is then solved exactly over Q, checked against all 88 constraints, and the face/edge incidence is
# rebuilt combinatorially (each vertex on exactly 3 planes, each face a single cycle, Euler V-E+F=2),
# which certifies conv(vertices) = P.  Areas and volume are exact rationals over |q|; lengths, angles,
# S and D are enclosed with mpmath interval arithmetic.
# Usage: python upper88.py [path/to/planes88.txt]
import sys
from fractions import Fraction as Fr
from itertools import combinations
import numpy as np
from scipy.spatial import ConvexHull
from mpmath import iv, mp

iv.dps = 50
mp.dps = 50
PI = iv.pi
Z = iv.mpf('5.0393')


T_SEEDS = [(9775, 2028, 793), (7250, 3979, -5628), (7604, 464, -6428), (9392, 1201, -3243),
           (7977, 5623, 2217), (8513, 4906, -1893), (5782, 5782, 5782), (8402, 2665, 4740)]


def seeds_T(seeds=T_SEEDS):
    signs = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    out = set()
    for (x, y, z) in seeds:
        for p in [(x, y, z), (y, z, x), (z, x, y)]:
            for sg in signs:
                out.add(tuple(sg[i] * p[i] for i in range(3)))
    return sorted(out), 10000


def solve3(A, rhs):
    (a, b, c), (d, e, f), (g, h, i) = A
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if det == 0:
        return None
    r1, r2, r3 = rhs
    x = r1 * (e * i - f * h) - b * (r2 * i - f * r3) + c * (r2 * h - e * r3)
    y = a * (r2 * i - f * r3) - r1 * (d * i - f * g) + c * (d * r3 - r2 * g)
    z = a * (e * r3 - r2 * h) - b * (d * r3 - r2 * g) + r1 * (d * h - e * g)
    return (Fr(x, det), Fr(y, det), Fr(z, det))


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def build(Q, H):
    m = len(Q)
    assert len(set(Q)) == m
    hull = ConvexHull(np.array(Q, float) / H)           # polar points; facets <-> vertices of P
    cand = set()
    for simp in hull.simplices:
        cand.add(tuple(sorted(int(i) for i in simp)))
    verts = {}
    for tri in cand:
        X = solve3([Q[i] for i in tri], [H, H, H])
        if X is None:
            continue
        vals = [dot(q, X) for q in Q]
        if any(v > H for v in vals):
            raise SystemExit("infeasible candidate vertex")
        on = tuple(i for i in range(m) if vals[i] == H)
        verts[X] = on
    V = list(verts)
    assert all(len(verts[X]) == 3 for X in V), "a vertex lies on >3 planes"
    # edges: pairs of vertices sharing exactly two planes
    by_pair = {}
    for X in V:
        for pr in combinations(verts[X], 2):
            by_pair.setdefault(pr, []).append(X)
    edges = {pr: xs for pr, xs in by_pair.items()}
    assert all(len(xs) == 2 for xs in edges.values()), "edge line not hit by exactly 2 vertices"
    faces = {}
    for i in range(m):
        es = [(pr, xs) for pr, xs in edges.items() if i in pr]
        assert len(es) >= 3, "plane %d is not a face" % i
        adj = {}
        for pr, (X1, X2) in es:
            adj.setdefault(X1, []).append(X2)
            adj.setdefault(X2, []).append(X1)
        assert all(len(v) == 2 for v in adj.values())
        start = es[0][1][0]
        cyc = [start]; prev = None; cur = start
        while True:
            nxt = adj[cur][0] if adj[cur][0] != prev else adj[cur][1]
            if nxt == start:
                break
            cyc.append(nxt); prev, cur = cur, nxt
        assert len(cyc) == len(adj), "face %d not a single cycle" % i
        faces[i] = cyc
    nV, nE, nF = len(V), len(edges), len(faces)
    assert nV - nE + nF == 2
    return V, verts, edges, faces


def measures(Q, H, V, edges, faces):
    area_iv = iv.mpf(0)
    vol = Fr(0)
    for i, cyc in faces.items():
        q = Q[i]
        cs = (Fr(0), Fr(0), Fr(0))
        for k in range(len(cyc)):
            c = cross(cyc[k], cyc[(k + 1) % len(cyc)])
            cs = (cs[0] + c[0], cs[1] + c[1], cs[2] + c[2])
        t = abs(dot(cs, q))                       # 2*area*|q|, exact
        qq = dot(q, q)
        area_iv += iv.mpf(t.numerator) / t.denominator / (2 * iv.sqrt(qq))
        vol += Fr(H) * t / (6 * qq)
    lam = iv.mpf(0)
    D = iv.mpf(0)
    for (i, j), (X1, X2) in edges.items():
        dx = tuple(X1[k] - X2[k] for k in range(3))
        l2 = dot(dx, dx)
        l = iv.sqrt(iv.mpf(l2.numerator) / l2.denominator)
        w = cross(Q[i], Q[j])
        beta = iv.atan2(iv.sqrt(dot(w, w)), iv.mpf(dot(Q[i], Q[j])))   # exterior angle
        lam += l
        D += l * (beta - PI / 3)
    v = iv.mpf(vol.numerator) / vol.denominator
    sc = v ** (-iv.mpf(1) / 3)
    return dict(V=v, A=area_iv, Lam=lam * sc, S=area_iv * sc ** 2, D=D * sc, Draw=D)


def pyramid(Hh):
    """unit-volume regular triangular pyramid of height Hh: exact formulas, interval enclosure."""
    Hh = iv.mpf(Hh)
    t = iv.sqrt(12 / (iv.sqrt(3) * Hh))            # base side: sqrt3/4 t^2 = 3/H
    Rc = t / iv.sqrt(3)
    P = [(Rc * iv.cos(2 * PI * k / 3), Rc * iv.sin(2 * PI * k / 3), iv.mpf(0)) for k in range(3)]
    apex = (iv.mpf(0), iv.mpf(0), Hh)

    def sub(u, v): return tuple(u[k] - v[k] for k in range(3))

    def norm(u): return iv.sqrt(dot(u, u))
    # outward normals
    nb = (iv.mpf(0), iv.mpf(0), iv.mpf(-1))
    nl = [cross(sub(P[(k + 1) % 3], P[k]), sub(apex, P[k])) for k in range(3)]
    S = 3 / Hh + sum(norm(n) / 2 for n in nl)
    D = iv.mpf(0)
    for k in range(3):   # base edge P_k P_{k+1}: faces base & lateral k
        n1, n2 = nb, nl[k]
        D += norm(sub(P[(k + 1) % 3], P[k])) * (iv.atan2(norm(cross(n1, n2)), dot(n1, n2)) - PI / 3)
    for k in range(3):   # lateral edge apex-P_k: lateral faces k-1 and k
        n1, n2 = nl[(k - 1) % 3], nl[k]
        D += norm(sub(apex, P[k])) * (iv.atan2(norm(cross(n1, n2)), dot(n1, n2)) - PI / 3)
    vol = (3 / Hh) * Hh / 3
    return S, D, vol


def out(x, k):
    """interval x printed with endpoints rounded outward to k decimals."""
    def dec(v):
        sg = '-' if v < 0 else ''
        st = str(abs(int(v))).rjust(k + 1, '0')
        return sg + st[:-k] + '.' + st[-k:]
    with mp.workdps(80):
        return f"[{dec(mp.floor(mp.mpf(x.a) * 10 ** k))}, {dec(mp.ceil(mp.mpf(x.b) * 10 ** k))}]"


def show(tag, x):
    print(f"  {tag:6s} {out(x, 20)}")


def report(name, Q, H, nmean, c):
    V, verts, edges, faces = build(Q, H)
    deg = {}
    for cyc in faces.values():
        deg[len(cyc)] = deg.get(len(cyc), 0) + 1
    print(f"{name}: planes={len(Q)} vertices={len(V)} edges={len(edges)} faces={len(faces)} face sizes={deg}")
    M = measures(Q, H, V, edges, faces)
    for k in ("V", "A", "Lam", "S", "D"):
        show(k, M[k])
    for n in nmean:
        N = n - 1
        Sp, Dp, _ = pyramid(iv.mpf(c) * N)
        tot = N * M["D"] + Dp
        mean = (N * M["S"] + Sp) / n
        print(f"  n={n}, needle H={c}*{N}: sum D in {out(tot, 12)} "
              f"mean in {out(mean, 15)}  "
              f"feasible&below 5.0393: {tot.a > 0 and mean.b < Z.a}")
    return M


def best_n(M, lo, hi):
    """for each n, the smallest feasible needle height (bisection, float-level) and resulting mean."""
    mp.dps = 30
    S_ = mp.mpf(M["S"].a); D_ = mp.mpf(M["D"].b)
    res = {}
    for n in range(lo, hi + 1):
        N = n - 1
        need = -N * D_
        a_, b_ = mp.mpf(1), mp.mpf(10) ** 6
        for _ in range(120):
            mid = (a_ + b_) / 2
            if mp.mpf(pyramid(mid)[1].a) >= need:
                b_ = mid
            else:
                a_ = mid
        Sp = mp.mpf(pyramid(b_)[0].b)
        res[n] = ((N * S_ + Sp) / n, b_ / N)
    return res


def all_heights(M, n):
    """Rigorous over ALL heights H > 0: lower bound for the mean of (n-1) cells M + one unit-volume regular
    triangular pyramid with sum D >= 0.  Inradius r = (sqrt3 H)^(-1/2), base side t = 2 sqrt3 r, lateral
    edge l = sqrt(H^2 + 4 r^2).  Base edges: exterior angle pi - theta <= pi.  Lateral edges: the outward
    normals have equal vertical part v and horizontal parts h at 120 deg, so cos(beta) = v^2 - h^2/2 =
    1 - 3h^2/2 >= -1/2, beta <= 2pi/3.  Hence D <= 3[t*2pi/3 + l*pi/3] = 2 pi t + pi l.
    Area: S >= base = 3/H = 3 sqrt3 r^2, and S >= lateral >= (3/2) t H = 3^(5/4) sqrt(H)."""
    N = n - 1
    need = (-N * M["D"]).a                      # sum D >= 0 needs D_pyr >= need
    pi, r3 = PI, iv.sqrt(3)
    c = (4 * r3 + 2) * pi
    # (a) H <= 1: l <= H + 2r <= 1 + 2r, so D <= pi + c r; feasibility forces r >= rA
    rA = (need - pi) / c
    meanA = (N * M["S"] + 3 * r3 * rA ** 2) / n
    # (b) H >= 1: r <= 3^(-1/4), D <= pi H + c 3^(-1/4) gives H >= H0; then r <= r0 and
    #     l <= H + 2 r0^2 / H0, so D <= pi H + 4 sqrt3 pi r0 + 2 pi r0^2/H0 gives H >= H1
    H0 = (need - c * iv.mpf(3) ** (-iv.mpf(1) / 4)) / pi
    r0 = 1 / iv.sqrt(r3 * H0)
    H1 = (need - 4 * r3 * pi * r0 - 2 * pi * r0 ** 2 / H0) / pi
    meanB = (N * M["S"] + iv.mpf(3) ** (iv.mpf(5) / 4) * iv.sqrt(H1)) / n
    return meanA, H1, meanB


if __name__ == "__main__":
    import mpmath, scipy
    print(f"# python {sys.version.split()[0]}, numpy {np.__version__}, scipy {scipy.__version__}, mpmath {mpmath.__version__}")
    print("control: unit-volume pyramid at H=8 (S, D, volume):", [iv.nstr(v, 15) for v in pyramid(8)])
    QT, HT = seeds_T()
    MT = report("T (8 seeds, tetrahedral rotations)", QT, HT, [5702, 5701], '7.9056')
    if len(sys.argv) > 1:
        QA = []
        for line in open(sys.argv[1]):
            if line.strip():
                a_, b_, c_, h_ = map(int, line.split())
                QA.append((a_, b_, c_)); HA = h_
        report("A (planes88.txt)", QA, HA, [5703, 5702], '7.9069')
    print("T with the cheapest feasible needle, tall branch H in [1, 1e6] only (float-level bisection):")
    for n, (mean, ratio) in best_n(MT, 5699, 5703).items():
        print(f"  n={n}: min mean {mp.nstr(mean, 12)}  (H/N={mp.nstr(ratio, 8)})  below 5.0393: {mean < mp.mpf('5.0393')}")
    print("T + regular triangular pyramid, ALL heights H > 0 (interval bound; H<=1 branch / H>=1 branch):")
    for n in (5699, 5700, 5701, 5702):            # n=5702 is a control: must print False
        mA, H1, mB = all_heights(MT, n)
        print(f"  n={n}: H<=1 mean > {out(mA, 3)}; H>=1 needs H > {out(H1, 6)}, mean > {out(mB, 12)}; "
              f"every feasible pyramid has mean > 5.0393: {mA.a > Z.b and mB.a > Z.b}")
    # negative control: change one seed (793 -> 800); the certified boxes for S and -D must then fail
    QP, HP = seeds_T([(9775, 2028, 800)] + T_SEEDS[1:])
    MP = report("perturbed T (seed 9775,2028,800)", QP, HP, [5702], '7.9056')
    inS = MP["S"].a > mp.mpf('4.893150218863') and MP["S"].b < mp.mpf('4.893150218864')
    inD = -MP["D"].b > mp.mpf('24.835876086276') and -MP["D"].a < mp.mpf('24.835876086277')
    print("  perturbed cell inside the record's S box:", inS, "; inside -D box:", inD)