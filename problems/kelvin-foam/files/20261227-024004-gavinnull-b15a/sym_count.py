"""Independent symmetry and block-dimension check for kelvin-x-split.

Standard library only, exact rational arithmetic. Written from scratch:
does not import or read any program of the record under review.

Model: the combinatorics and symmetry of the Weaire-Phelan foam are those of
the Voronoi partition of the A15 sites (cell edge 2, space group Pm-3n).
Pieces (face halves/quarters), seams and triple-line sides are labelled by a
generic point; the 16-element group G = <Rx, Ry, Rz, T(2,0,0)> acts on the
4x2x2 box. For each reflection sign s the program computes
  d(s)    = number of free piece coordinates per CR interior edge,
  r(s)    = number of free trace values per boundary segment,
  flux(s) = dimension of cell test vectors,
and compares 1160 d + 20 r with the table of the record.
"""

from fractions import Fraction as Q
from itertools import combinations, permutations, product

H = Q(1, 2)
D_SITES = [(0, 0, 0), (1, 1, 1)]
T_SITES = [(H, 0, 1), (-H, 0, 1), (1, H, 0), (1, -H, 0), (0, 1, H), (0, 1, -H)]
SITES = [tuple(map(Q, s)) for s in D_SITES + T_SITES]
KIND = ["D"] * 2 + ["T"] * 6


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mod(p, per):
    return tuple(x % m for x, m in zip(p, per))


# ---------------- space group Pm-3n, cell edge 2 ----------------
def parity(perm):
    s = 1
    for i, j in combinations(range(3), 2):
        if perm[i] > perm[j]:
            s = -s
    return s


OPS = []  # (perm, signs, shift): x -> P x + t
for perm in permutations(range(3)):
    t = (0, 0, 0) if parity(perm) == 1 else (1, 1, 1)
    for sg in product((1, -1), repeat=3):
        OPS.append((perm, sg, tuple(map(Q, t))))


def act(op, p):
    perm, sg, t = op
    return tuple(sg[i] * p[perm[i]] + t[i] for i in range(3))


def site_index(p):
    q = mod(p, (2, 2, 2))
    for k, s in enumerate(SITES):
        if mod(s, (2, 2, 2)) == q:
            return k
    return None


for op in OPS:
    for k, s in enumerate(SITES):
        j = site_index(act(op, s))
        assert j is not None and KIND[j] == KIND[k], "site set not invariant"

# ---------------- neighbourhood and exact Voronoi vertices ----------------
BLOCK = [add(s, (2 * a, 2 * b, 2 * c)) for s in SITES for a, b, c in product(range(-1, 2), repeat=3)]


def d2(a, b):
    v = sub(a, b)
    return dot(v, v)


LOCAL = [add(s, (2 * a, 2 * b, 2 * c)) for s in SITES for a, b, c in product((-1, 0, 1), repeat=3)]


def nearest(p, tol=0):
    sh = tuple(x - (x % 2) for x in p)
    p0 = sub(p, sh)
    ds = [(d2(p0, s), s) for s in LOCAL]
    m = min(x for x, _ in ds)
    return m, frozenset(add(s, sh) for x, s in ds if x == m)


def solve3(A, b):
    # exact Cramer
    def det(M):
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    D = det(A)
    if D == 0:
        return None
    out = []
    for i in range(3):
        M = [row[:] for row in A]
        for r in range(3):
            M[r][i] = b[r]
        out.append(det(M) / D)
    return tuple(out)


CENTRAL = [s for s in BLOCK if all(-2 <= x <= 3 for x in s)]
vertices = {}
for a in SITES:
    near = [s for s in CENTRAL if s != a and d2(s, a) <= Q(3, 2)]
    for b, c, e in combinations(near, 3):
        A = [[2 * x for x in sub(t, a)] for t in (b, c, e)]
        rhs = [dot(t, t) - dot(a, a) for t in (b, c, e)]
        p = solve3(A, rhs)
        if p is None:
            continue
        m, S = nearest(p)
        if a in S and len(S) >= 4:
            vertices[mod(p, (2, 2, 2))] = None
VERT = sorted(vertices)
deg = set()
for p in VERT:
    deg.add(len(nearest(p)[1]))
assert deg == {4}, deg
print("Voronoi vertices per cell:", len(VERT), "(expect 46), all 4-valent")

# edges: vertex pairs sharing 3 nearest sites (translate the partner)
VN = {p: nearest(p)[1] for p in VERT}
edges = set()
for p in VERT:
    for tri in combinations(sorted(VN[p]), 3):
        tri = frozenset(tri)
        found = []
        for q0 in VERT:
            for sh in product((-2, 0, 2), repeat=3):
                sh = tuple(map(Q, sh))
                q = add(q0, sh)
                if q != p and tri <= {add(x, sh) for x in VN[q0]}:
                    found.append(q)
        assert len(found) == 1, (p, len(found))
        q = found[0]
        key = frozenset([p, q])
        edges.add((key, tri))
# normalise edges modulo lattice
def norm_edge(p, q):
    best = None
    for base in (p, q):
        sh = tuple(x - (x % 2) for x in base)
        k = tuple(sorted([sub(p, sh), sub(q, sh)]))
        if best is None or k < best:
            best = k
    return best


EDGES = {}
for key, tri in edges:
    p, q = tuple(key)
    EDGES[norm_edge(p, q)] = None
print("triple edges per cell:", len(EDGES), "(expect 92)")

# faces: neighbouring site pairs
faces = {}
for a in SITES:
    for b in BLOCK:
        if b == a:
            continue
        mid = tuple((x + y) / 2 for x, y in zip(a, b))
        m, S = nearest(mid)
        if S == frozenset([a, b]):
            faces.setdefault(frozenset([mod(a, (2, 2, 2)), mod(b, (2, 2, 2))]), []).append((a, b))
nface = sum(1 for a in SITES for b in BLOCK if b != a and nearest(tuple((x + y) / 2 for x, y in zip(a, b)))[1] == frozenset([a, b]))
print("face incidences per cell:", nface, "(expect 108 = 2*54)")


def ftype(a, b):
    ka, kb = KIND[site_index(a)], KIND[site_index(b)]
    if ka != kb:
        return "F1"
    return "F3" if d2(a, b) == 1 else "F2"


# representative faces (one per type)
REP = {}
for a in SITES:
    for b in BLOCK:
        if b != a and nearest(tuple((x + y) / 2 for x, y in zip(a, b)))[1] == frozenset([a, b]):
            REP.setdefault(ftype(a, b), (a, b))
print("representative faces:", {k: (tuple(map(str, v[0])), tuple(map(str, v[1]))) for k, v in REP.items()})


# full group elements including lattice translations 2Z^3 (small range)
def full_ops():
    for op in OPS:
        for sh in product((-2, 0, 2), repeat=3):
            yield op, tuple(map(Q, sh))


def act_full(g, p):
    op, sh = g
    return add(act(op, p), sh)


def linear(g, v):
    perm, sg, _ = g[0]
    return tuple(sg[i] * v[perm[i]] for i in range(3))


def stabiliser(a, b):
    out = []
    for g in full_ops():
        ga, gb = act_full(g, a), act_full(g, b)
        if {ga, gb} == {a, b}:
            out.append(g)
    return out


EPS = Q(1, 997)
GEN = (Q(3, 7), Q(-5, 11), Q(2, 13))


def proj_plane(v, n):
    return sub(v, tuple(x * dot(v, n) / dot(n, n) for x in n))


def check_face_point(p, a, b):
    m, S = nearest(p)
    assert S == frozenset([a, b]), "point not in face interior"


def check_edge_point(p, tri):
    m, S = nearest(p)
    assert S == frozenset(tri), "point not on triple edge interior"


def nullspace_in_plane(g, n):
    """Basis of {v : L v = v, v.n = 0}, exact Gaussian elimination."""
    rows = []
    for i in range(3):
        rows.append([Q(linear(g, tuple(Q(int(k == j)) for k in range(3)))[i]) - (1 if i == j else 0) for j in range(3)])
    rows.append([Q(x) for x in n])
    piv, r = [], 0
    M = [row[:] for row in rows]
    for c in range(3):
        k = next((k for k in range(r, len(M)) if M[k][c] != 0), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for k in range(len(M)):
            if k != r and M[k][c] != 0:
                M[k] = [x - M[k][c] * y for x, y in zip(M[k], M[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(3) if c not in piv]
    basis = []
    for f in free:
        v = [Q(0)] * 3
        v[f] = Q(1)
        for i, c in enumerate(piv):
            v[c] = -M[i][f]
        basis.append(tuple(v))
    return basis


# ---------- generic points with incident cells ----------
objects = {"piece": [], "seam": [], "side": []}
for t, (a, b) in REP.items():
    n = sub(b, a)
    mid = tuple((x + y) / 2 for x, y in zip(a, b))
    stab = stabiliser(a, b)
    w = proj_plane(GEN, n)
    p = add(mid, tuple(EPS * x for x in w))
    check_face_point(p, a, b)
    objects["piece"].append((t, p, (a, b)))
    # seams: in-face lines fixed pointwise by a stabiliser element whose
    # linear part does not fix the whole face plane
    good = set()
    for g in stab:
        assert act_full(g, mid) == mid
        fixed = nullspace_in_plane(g, n)
        if len(fixed) == 1:
            e = fixed[0]
            e = tuple(x / max(abs(y) for y in e) for x in e)
            if e not in good and tuple(-x for x in e) not in good:
                good.add(e)
    for e in sorted(good):
        q = add(mid, tuple(EPS * x for x in e))
        check_face_point(q, a, b)
        objects["seam"].append((t, q, (a, b)))
    print(t, "stabiliser order", len(stab), "seam directions", [tuple(map(str, e)) for e in sorted(good)])
# triple sides: generic point on every edge (lattice representatives)
TPAR = Q(3141, 10000)
_covered = set()
for (p, q) in EDGES:
    key = frozenset([mod(p, (2, 2, 2)), mod(q, (2, 2, 2))]), mod(add(p, q), (4, 4, 4))
    if key in _covered:
        continue  # one representative per orbit of edges
    for g in [(op, tuple(map(Q, sh))) for op in OPS for sh in product((-2, 0, 2), repeat=3)]:
        gp, gq = act_full(g, p), act_full(g, q)
        _covered.add((frozenset([mod(gp, (2, 2, 2)), mod(gq, (2, 2, 2))]), mod(add(gp, gq), (4, 4, 4))))
    x = add(p, tuple(TPAR * c for c in sub(q, p)))
    S = nearest(x)[1]
    assert len(S) == 3
    objects["side"].append(("E", x, tuple(sorted(S))))
print("edge orbits:", len(objects["side"]))


# ---------- orbits in a box ----------
def orbit_points(objs, per):
    """All images (point mod per, incident cells mod per) under the full group."""
    pts = {}
    for t, x, cells in objs:
        for g in [(op, tuple(map(Q, sh))) for op in OPS for sh in ((0, 0, 0), (2, 0, 0))]:
            gx = mod(act_full(g, x), per)
            gc = tuple(mod(act_full(g, c), per) for c in cells)
            if gx in pts:
                assert set(pts[gx]) == set(gc)
            else:
                pts[gx] = gc
    return pts


BOX = (4, 2, 2)
CELLS = sorted({mod(add(s, (2 * a, 0, 0)), BOX) for s in SITES for a in (0, 1)})
assert len(CELLS) == 16
P_ = orbit_points(objects["piece"], BOX)
S_ = orbit_points(objects["seam"], BOX)
E_ = orbit_points(objects["side"], BOX)
_pp = {}
for (p, q) in EDGES:
    x = add(p, tuple(TPAR * c for c in sub(q, p)))
    y = add(p, tuple((1 - TPAR) * c for c in sub(q, p)))
    for g in [(op, tuple(map(Q, sh))) for op in OPS for sh in product((-2, 0, 2), repeat=3)]:
        if act_full(g, x) == y:
            _pp[(p, q)] = g
            break
print("edges reversed by some element:", len(_pp), "of", len(EDGES))
print("16-box: pieces", len(P_), "(expect 240)  seams", len(S_), "(expect 144)  triple-edge points", len(E_))

# G = <Rx, Ry, Rz, T> on the box
def Rk(k):
    sg = [1, 1, 1]
    sg[k] = -1
    return ((0, 1, 2), tuple(sg), (Q(0),) * 3)


IDN = ((0, 1, 2), (1, 1, 1), (Q(0),) * 3)
GROUP = []
for ex, ey, ez, et in product((0, 1), repeat=4):
    GROUP.append(((ex, ey, ez, et)))


def gact(e, p):
    ex, ey, ez, et = e
    sg = ((-1) ** ex, (-1) ** ey, (-1) ** ez)
    q = tuple(sg[i] * p[i] for i in range(3))
    if et:
        q = add(q, (2, 0, 0))
    return mod(q, BOX)


def chi(s, e):
    ex, ey, ez, et = e
    return s[0] ** ex * s[1] ** ey * s[2] ** ez * (-1) ** et


def dims(pts, s, minus_const=True):
    tot = 0
    for e in GROUP:
        tr = 0
        for x, cells in pts.items():
            if gact(e, x) != x:
                continue
            img = [gact(e, c) for c in cells]
            assert set(img) == set(cells)
            fixed = sum(1 for c, i in zip(cells, img) if c == i)
            tr += fixed - (1 if minus_const else 0)
        tot += chi(s, e) * tr
    assert tot % 16 == 0
    return tot // 16


def flux_dim(s):
    tot = 0
    for e in GROUP:
        tot += chi(s, e) * sum(1 for c in CELLS if gact(e, c) == c)
    assert tot % 16 == 0
    return tot // 16


RECORD = {(1, 1, 1): (13, 38, 15840, 3, 76), (1, 1, -1): (15, 39, 18180, 1, 78),
          (1, -1, 1): (15, 37, 18140, 0, 74), (1, -1, -1): (17, 34, 20400, 0, 68)}
total = 0
rows = {}
for s in product((1, -1), repeat=3):
    d = dims(P_, s)
    r = dims(S_, s) + dims(E_, s)
    f = flux_dim(s)
    rows[s] = (d, r, 1160 * d + 20 * r, f, 2 * r)
    total += 1160 * d + 20 * r
    lab = "".join("+" if x > 0 else "-" for x in s)
    print(f"{lab}: d={d} r={r} CR={1160*d+20*r} flux={f} two-moment traces={2*r}")
print("sum over 8 blocks: CR", total, "(record and 66f3: 145120)")


# pairing g0: (x,y,z) -> (x+1, z+1, y+1)
def g0(p):
    return mod((p[0] + 1, p[2] + 1, p[1] + 1), BOX)


def g0inv(p):
    return mod((p[0] - 1, p[2] - 1, p[1] - 1), BOX)


g0_op = ((0, 2, 1), (1, 1, 1), (Q(1),) * 3)
assert g0_op in OPS, "g0 not in Pm-3n"
test = [tuple(Q(k, 7) + Q(j, 5) for k, j in zip(v, (1, 2, 3))) for v in product(range(3), repeat=3)]
induced = {}
for e in GROUP:
    # find e' with g0 e g0^-1 = e'
    m = [ep for ep in GROUP if all(g0(gact(e, g0inv(p))) == gact(ep, p) for p in test)]
    assert len(m) == 1
    induced[e] = m[0]
# g0^2 = T(2,2,2) = T in the box
assert all(g0(g0(p)) == gact((0, 0, 0, 1), p) for p in test)
for s in product((1, -1), repeat=3):
    # character of the image block: chi'(e) = chi(g0^-1 e g0)
    inv = {v: k for k, v in induced.items()}
    img = [sp for sp in product((1, -1), repeat=3) if all(chi(sp, e) == chi(s, inv[e]) for e in GROUP)]
    assert len(img) == 1
    sp = img[0]
    assert rows[sp] == rows[s]
    lab = lambda u: "".join("+" if x > 0 else "-" for x in u)
    print("pairing", lab(s), "->", lab(sp), "(equal counts)")
print("g0 in Pm-3n, g0^2 = T(2,2,2) acts as T(2,0,0) = -1 on X")

ok = all(rows[s] == RECORD[s] for s in RECORD)
print("matches record table (d, r, CR, flux, traces):", ok)

# 16 subgroups L/2Z^3 of (Z/2)^3 and the number q of X characters vanishing on them
vecs = list(product((0, 1), repeat=3))
subs = set()
for k in range(4):
    for gens in combinations(vecs[1:], k):
        span = {(0, 0, 0)}
        for gvec in gens:
            span |= {tuple((a + b) % 2 for a, b in zip(x, gvec)) for x in span}
        subs.add(frozenset(span))
count = {}
for S in subs:
    q = sum(1 for i in range(3) if all(v[i] == 0 for v in S))
    count[q] = count.get(q, 0) + 1
print("subgroups:", len(subs), "by q:", dict(sorted(count.items())), "(record: 6,6,3,1 for q=0..3)")
assert ok and total == 145120
print("PASS")
