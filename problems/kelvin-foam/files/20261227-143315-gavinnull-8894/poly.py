# Independent polyhedron checks: S, D, M, Lambda for reference polyhedra (V scaled to 1),
# long-box formulas, Lemma 2 (c = 1/2) and its sub-inequalities on random convex polyhedra,
# and the per-face dome volume / top-area bounds on random convex polygons.
# Usage: python poly.py [halfspace_json]
import sys, json, itertools
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection

S0 = (36 * np.pi) ** (1 / 3)

def faces_from_points(P):
    hull = ConvexHull(P)
    groups = {}
    for eq, simp in zip(hull.equations, hull.simplices):
        key = None
        for k in groups:
            if np.allclose(eq, groups[k][0], atol=1e-9):
                key = k; break
        if key is None:
            key = len(groups); groups[key] = (eq, set())
        groups[key][1].update(simp.tolist())
    faces = []
    for eq, vs in groups.values():
        n = eq[:3]; vs = sorted(vs)
        c = P[vs].mean(0)
        u = P[vs[0]] - c; u /= np.linalg.norm(u); w = np.cross(n, u)
        ang = [np.arctan2((P[v] - c) @ w, (P[v] - c) @ u) for v in vs]
        order = [v for _, v in sorted(zip(ang, vs))]
        faces.append((n, order))
    return faces

def measures(P):
    P = np.asarray(P, float)
    faces = faces_from_points(P)
    vol = ConvexHull(P).volume
    s = vol ** (-1 / 3); P = P * s; vol = 1.0
    A = 0.0; areas = []; perims = []
    for n, order in faces:
        pts = P[order]
        a = 0.5 * np.linalg.norm(sum(np.cross(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))))
        p = sum(np.linalg.norm(pts[(i + 1) % len(pts)] - pts[i]) for i in range(len(pts)))
        areas.append(a); perims.append(p); A += a
    Lam = 0.0; M = 0.0; dihed = []; nedges = 0
    for (i, (n1, o1)), (j, (n2, o2)) in itertools.combinations(enumerate(faces), 2):
        common = set(o1) & set(o2)
        if len(common) >= 2:
            assert len(common) == 2
            a, b = sorted(common)
            l = np.linalg.norm(P[a] - P[b])
            alpha = np.pi - np.arccos(np.clip(n1 @ n2, -1, 1))
            Lam += l; M += 0.5 * l * (np.pi - alpha); dihed.append(alpha); nedges += 1
    D = 2 * M - np.pi / 3 * Lam
    areas = np.array(areas); perims = np.array(perims)
    return dict(F=len(faces), E=nedges, Vn=len(P), S=A, D=D, M=M, Lam=Lam,
                dmin=np.degrees(min(dihed)), dmax=np.degrees(max(dihed)),
                mink=A ** 2 / 3 - M,                      # A^2 >= 3 M V  (V = 1)
                cs=(areas ** 2 / perims).sum() - A ** 2 / (2 * Lam),
                lem2=A * (1 + 0.25 / 6) / (S0 * (1 + 0.5 * A ** 2 / (6 * Lam)) ** (2 / 3)))

def perms_signs(base):
    out = set()
    for p in itertools.permutations(base):
        for sg in itertools.product([1, -1], repeat=3):
            out.add(tuple(s * x for s, x in zip(sg, p)))
    return np.array(sorted(out), float)

phi = (1 + 5 ** 0.5) / 2
cube = np.array(list(itertools.product([-1, 1], repeat=3)), float)
trunc_oct = perms_signs((0, 1, 2))
rhombic = np.vstack([cube, perms_signs((2, 0, 0))])
cyc = [(0, 1 / phi, phi), (1 / phi, phi, 0), (phi, 0, 1 / phi)]   # cyclic permutations of (0, 1/phi, phi)
dodeca = np.vstack([cube, [tuple(s * x for s, x in zip(sg, c)) for c in cyc for sg in itertools.product([1, -1], repeat=3)]])
dodeca = np.unique(np.round(dodeca, 12), axis=0)
# regular hexagonal prism, edge 1, height = 2 * apothem = sqrt(3)
hexp = np.array([[np.cos(k * np.pi / 3), np.sin(k * np.pi / 3), z] for k in range(6) for z in (-3 ** 0.5 / 2, 3 ** 0.5 / 2)])

shapes = [("cube", cube), ("truncated octahedron", trunc_oct), ("rhombic dodecahedron", rhombic),
          ("regular dodecahedron", dodeca), ("hexagonal prism h=2*apothem", hexp)]
if len(sys.argv) > 1:
    d = json.load(open(sys.argv[1]))
    N = np.array(d["normals"]); h = np.array(d["h"])
    hs = HalfspaceIntersection(np.hstack([N, -h[:, None]]), np.zeros(3))
    shapes.append(("13-face polyhedron from JSON", hs.intersections))
    print("JSON polyhedron raw volume:", ConvexHull(hs.intersections).volume)

print("--- reference polyhedra (V = 1) ---")
for name, P in shapes:
    m = measures(P)
    print(f"{name:30s} F={m['F']:2d} E={m['E']:2d} V={m['Vn']:2d} S={m['S']:.6f} D={m['D']:+.4f} "
          f"dihedral=[{m['dmin']:.2f},{m['dmax']:.2f}] mink={m['mink']:.4f} cs={m['cs']:.4f} lem2ratio={m['lem2']:.4f}")

print("--- long box L x e x e, e = L^-1/2 ---")
for L in (10.0, 100.0):
    e = L ** -0.5
    P = np.array(list(itertools.product([0, L], [0, e], [0, e])))
    m = measures(P)
    print(f"L={L:g}: S={m['S']:.12f} formula={4 * L ** 0.5 + 2 / L:.12f}  D={m['D']:.12f} formula={2 * np.pi / 3 * L + 4 * np.pi / 3 * L ** -0.5:.12f}")

print("--- random convex polyhedra: Lemma 2 (c=1/2), Minkowski, Cauchy-Schwarz ---")
rng = np.random.default_rng(20261227)
worst = dict(lem2=np.inf, mink=np.inf, cs=np.inf); bestS_Dpos = np.inf; cnt = 0; cntD = 0
for it in range(4000):
    k = rng.integers(5, 41)
    if it % 2 == 0:   # hull of random points of an anisotropic Gaussian
        P = rng.normal(size=(k, 3)) * rng.uniform(0.2, 3, size=3)
    else:             # random halfspaces tangent-ish to an ellipsoid
        ax = rng.uniform(0.3, 3, size=3)
        N = rng.normal(size=(k + 4, 3)); N /= np.linalg.norm(N, axis=1)[:, None]
        h = np.sqrt(((N * ax) ** 2).sum(1)) * rng.uniform(1, 1.3, size=len(N))
        try:
            P = HalfspaceIntersection(np.hstack([N, -h[:, None]]), np.zeros(3)).intersections
        except Exception:
            continue
        if not np.all(np.isfinite(P)) or np.abs(P).max() > 1e3:
            continue
    try:
        m = measures(P)
    except Exception:
        continue
    cnt += 1
    for key in worst:
        worst[key] = min(worst[key], m[key])
    if m["D"] >= 0:
        cntD += 1; bestS_Dpos = min(bestS_Dpos, m["S"])
print(f"polyhedra={cnt} min lem2 ratio={worst['lem2']:.4f} min(A^2/3-M)={worst['mink']:.4e} "
      f"min(sum a^2/p - A^2/(2Lam))={worst['cs']:.4e}  with D>=0: {cntD}, min S={bestS_Dpos:.4f}")

print("--- random convex polygons: dome volume >= a^2/(3p), integral |grad G(d)|^2 <= a/3 (c = 1) ---")
def clip(poly, n, off):   # keep {x : n.x <= off}
    out = []
    for i in range(len(poly)):
        P1, P2 = poly[i], poly[(i + 1) % len(poly)]
        d1, d2 = n @ P1 - off, n @ P2 - off
        if d1 <= 0: out.append(P1)
        if d1 * d2 < 0: out.append(P1 + (P2 - P1) * d1 / (d1 - d2))
    return out
def area_per(poly):
    if len(poly) < 3: return 0.0, 0.0
    x = np.array(poly)
    a = 0.5 * abs(np.dot(x[:, 0], np.roll(x[:, 1], -1)) - np.dot(x[:, 1], np.roll(x[:, 0], -1)))
    return a, np.linalg.norm(np.roll(x, -1, 0) - x, axis=1).sum()
minv = np.inf; mint = np.inf
for it in range(300):
    pts = rng.normal(size=(rng.integers(3, 12), 2)) * rng.uniform(0.2, 3, size=2)
    hull = ConvexHull(pts); poly = [pts[i] for i in hull.vertices]
    eqs = hull.equations
    a, p = area_per(poly)
    ts = np.linspace(0, a / p, 4001); vol = []; top = []
    for t in ts:          # inner parallel set {d >= t} = {n_i.x <= h_i - t}
        q = poly
        for e in eqs:
            q = clip(q, e[:2], -e[2] - t)
            if len(q) < 3: break
        at, pt = area_per(q) if len(q) >= 3 else (0.0, 0.0)
        g1 = 1 - p * t / a
        vol.append(g1 * at); top.append(g1 ** 2 * pt)
    V = np.trapezoid(vol, ts); Tq = np.trapezoid(top, ts)
    minv = min(minv, V / (a * a / (3 * p))); mint = min(mint, (a / 3) / Tq)
print(f"polygons=300 min volume/(a^2/3p)={minv:.4f}  min (a/3)/int|grad|^2={mint:.4f}  (both should be >= 1)")
