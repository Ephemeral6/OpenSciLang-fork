"""Independent checks for record kelvin-angle-all (written from scratch).
Exact: sympy over Q(sqrt5) / Q.  Intervals: mpmath.iv.  Float: numpy/scipy
only for the convex hull identification and numeric probes.
CC BY 4.0.  Python 3.9+, numpy, scipy, sympy, mpmath.
"""
import itertools, random
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from mpmath import iv, mp
from scipy.spatial import ConvexHull

iv.dps = 60
mp.dps = 60
Z = iv.mpf('5.0393')
ZQ = sp.Rational(50393, 10000)
ok = lambda cond, msg: (_ for _ in ()).throw(AssertionError(msg)) if not cond else print("  ok:", msg)

def ivacos(c, lo=0.0, hi=3.2):
    """Rigorous enclosure of arccos(c), c an interval, by bisection with iv.cos."""
    lo, hi = iv.mpf(0), iv.pi.b
    L, H = mp.mpf(0), mp.mpf(hi)
    for _ in range(220):          # left end: largest x with cos(x) > c.b
        m = (L + H) / 2
        if iv.cos(iv.mpf(m)).a > c.b: L = m
        else: H = m
    left = L
    L, H = mp.mpf(0), mp.mpf(hi)
    for _ in range(220):          # right end: smallest x with cos(x) < c.a
        m = (L + H) / 2
        if iv.cos(iv.mpf(m)).b < c.a: H = m
        else: L = m
    return iv.mpf([left, H])

# ---------------------------------------------------------------- A. geometry
print("A. ten-direction zonotope")
s5 = sp.sqrt(5); phi = (1 + s5) / 2
V = [sp.Matrix([1, u, v]) for u in (1, -1) for v in (1, -1)]
for sg in (1, -1):
    x = [0, 1 / phi, sg * phi]
    for i in range(3):
        V.append(sp.Matrix(x[i:] + x[:i]))
ok(all(sp.simplify(v.dot(v) - 3) == 0 for v in V), "10 vectors of length sqrt3")
vol = sum(sp.Abs(sp.Matrix.hstack(*t).det()) for t in itertools.combinations(V, 3))
area = 2 * sum(sp.sqrt(sp.expand(v.cross(w).dot(v.cross(w)))) for v, w in itertools.combinations(V, 2))
vol = sp.nsimplify(sp.simplify(vol)); area = sp.simplify(area)
ok(sp.simplify(vol - (140 + 80 * s5)) == 0, f"volume = {vol}")
ok(sp.simplify(area - (60 + 120 * sp.sqrt(2))) == 0, f"area = {area}")

# independent float hull: faces, edges, dihedral angles
Vf = np.array([[float(c) for c in v] for v in V])
pts = np.array([0.5 * (np.array(sg) @ Vf) for sg in itertools.product((1, -1), repeat=10)])
hull = ConvexHull(pts)
ok(abs(hull.volume - float(vol)) < 1e-9 and abs(hull.area - float(area)) < 1e-9, "hull volume/area agree")
faces = {}
for eq, simp in zip(hull.equations, hull.simplices):
    key = tuple(np.round(eq, 8))
    faces.setdefault(key, set()).update(simp.tolist())
faces = list(faces.items())
ok(len(faces) == 90, f"{len(faces)} faces")
edges = []
for (e1, s1), (e2, s2) in itertools.combinations(faces, 2):
    sh = s1 & s2
    if len(sh) >= 2:
        assert len(sh) == 2
        p, q = (pts[i] for i in sh)
        d = q - p
        n1, n2 = np.array(e1[:3]), np.array(e2[:3])
        i = int(np.argmax([abs(d @ v) / np.linalg.norm(d) / 3 ** .5 for v in Vf]))
        edges.append((np.linalg.norm(d), n1 @ n2, i, e1, e2))
ok(len(edges) == 180, "180 edges")
lens = np.array([e[0] for e in edges])
ok(np.ptp(lens) < 1e-9 and abs(lens[0] - 3 ** .5) < 1e-9, "all edges length sqrt3 (unscaled)")
ca2 = (7 + 3 * s5) / 16; cb2 = ((1 + 3 * s5) / 8) ** 2
# exact exterior-angle cosine for each hull edge: normals are +-(v_i x v_j)
def exact_normal(i, eqn):
    n = np.array(eqn[:3])
    best = max((j for j in range(10) if j != i),
               key=lambda j: abs(n @ np.cross(Vf[i], Vf[j])) / np.linalg.norm(np.cross(Vf[i], Vf[j])))
    c = V[i].cross(V[best]); sgn = 1 if n @ np.array([float(t) for t in c]) > 0 else -1
    return sgn * c
cnt = {"a": 0, "b": 0}
for _, cosf, i, e1, e2 in edges:
    m1, m2 = exact_normal(i, e1), exact_normal(i, e2)
    dot = sp.expand(m1.dot(m2)); nn = sp.expand(m1.dot(m1) * m2.dot(m2))
    assert float(dot) > 0
    c2 = sp.radsimp(sp.expand(dot ** 2) / nn)
    if sp.simplify(c2 - ca2) == 0: cnt["a"] += 1
    elif sp.simplify(c2 - cb2) == 0: cnt["b"] += 1
    else: raise AssertionError("unknown angle")
ok(cnt == {"a": 120, "b": 60}, f"exterior angle classes {cnt} (exact cos^2 in Q(sqrt5))")
# exact 2a+b = pi/3 : cos(2a+b)=1/2 with 0<2a+b<pi
ca, cb = sp.sqrt(ca2), (1 + 3 * s5) / 8
sa, sb = sp.sqrt(1 - ca2), sp.sqrt(1 - cb2)
cos2ab = (2 * ca2 - 1) * cb - 2 * sa * ca * sb
xs = sp.Symbol('x')
ok(sp.minimal_polynomial(cos2ab, xs) == 2 * xs - 1, "cos(2a+b) = 1/2 exactly (minimal polynomial)")
ok(sp.minimal_polynomial(2 * cb, xs) == 4 * xs**2 - 2 * xs - 11,
   "2cos b not an algebraic integer => b/pi irrational, so (pi,b) is a Q-basis of the angles")

# ------------------------------------------------------- B. prism + averages
print("B. prism, list decomposition, averages (intervals)")
s5i = iv.sqrt(5)
cai = iv.sqrt((7 + 3 * s5i) / 16); cbi = (1 + 3 * s5i) / 8
sai = iv.sqrt(1 - cai**2); sbi = iv.sqrt(1 - cbi**2)
a = ivacos(cai); b = ivacos(cbi)
ok(abs(mp.mpf((2 * a + b - iv.pi / 3).mid)) < mp.mpf(10)**-50, "interval check 2a+b-pi/3 ~ 0")
scale = iv.cbrt(140 + 80 * s5i) if hasattr(iv, 'cbrt') else (140 + 80 * s5i) ** (iv.mpf(1) / 3)
S = (60 + 120 * iv.sqrt(2)) / scale**2
l = iv.sqrt(3) / scale
# cot of half angles of C=2a, D=a+b, E=(pi+b)/2, all algebraic
cotC = cai / sai
cab = cai * cbi - sai * sbi; sab = sai * cbi + cai * sbi
cotD = (1 + cab) / sab
cotE = (1 - iv.sqrt((1 - cbi) / 2)) / iv.sqrt((1 + cbi) / 2)   # cos E = -sin(b/2), sin E = cos(b/2)
p2 = 4 * (cotC + cotD + cotE); p = iv.sqrt(p2)
print("  S =", iv.nstr(S, 16), " l =", iv.nstr(l, 16), " p =", iv.nstr(p, 16))
def mean(N):
    H = 40 * N * l
    return (N * S + p * iv.sqrt(H) + 2 / H) / (N + 1)
m7, m8 = mean(18107), mean(18108)
print("  mean(18107) in", iv.nstr(m7, 16)); print("  mean(18108) in", iv.nstr(m8, 16))
ok(m7.a > Z.b and m8.b < Z.a, "N=18107 above Z, N=18108 below Z")
r = Z - S
ok((p * iv.sqrt(40 * l) / (2 * r)) ** 2 < 18108, "mean decreasing past 18108 => all N>=18108 work")
# exact lists in the basis (pi, b): a = pi/6 - b/2
A_ = (Fr(5, 6), Fr(1, 2)); B_ = (Fr(1), Fr(-1)); C_ = (Fr(1, 3), Fr(-1))
D_ = (Fr(1, 6), Fr(1, 2)); E_ = (Fr(1, 2), Fr(1, 2)); R_ = (Fr(1, 2), Fr(0))
ang = {"A": A_, "B": B_, "C": C_, "D": D_, "E": E_, "R": R_}
tot = lambda lst: tuple(sum(ang[k][j] for k in lst) for j in (0, 1))
for lst in ("AAC", "ABD", "BEE", "RRRR"):
    ok(tot(lst) == (2, 0), f"list {lst} sums to 2pi exactly")
ok(tot("CDE") == (1, 0), "triangle angles C+D+E = pi")
# lengths with H = 40 N l, unit N l = 1: A 120 = 2H/40.. -> rows AAC(H) ABD(H) BEE(H/2)
h = 40
use = {"A": 2 * h + h, "B": h + h / 2, "C": h, "D": h, "E": 2 * (h / 2)}
ok(use == {"A": 120, "B": 60, "C": 40, "D": 40, "E": 40}, "lengths used exactly: A 120Nl, B 60Nl, C=D=E=H")
# LP over ALL 2pi-lists of {A..E,R}: which heights h=H/(Nl) are feasible?
mins = min(float(v[0]) * np.pi + float(v[1]) * float(b.mid) for v in ang.values())
kmax = int(2 * np.pi / mins)
keys = list(ang)
M6 = np.array([[int(6 * ang[k][j]) for k in keys] for j in (0, 1)])   # exact: all coords in Z/6
grid6 = np.array(list(itertools.product(range(kmax + 1), repeat=6)))
hit = (grid6 @ M6.T == np.array([12, 0])).all(1)
rows = [tuple(int(c) for c in n) for n in grid6[hit]]
print("  number of exact 2pi-lists over {A,B,C,D,E,R}:", len(rows))
print("  rows (nA,nB,nC,nD,nE,nR):", rows)
# exact necessity: every row has nA <= 2nC + nD, so A-length 120 <= 2h + h, i.e. h >= 40
ok(all(n[0] <= 2 * n[2] + n[3] for n in rows), "every 2pi-list has nA <= 2nC+nD  =>  120 <= 3h, h >= 40")
# exact sufficiency for every h >= 40 and every right-angle length yR >= 0:
# h=40 part AAC*40 + ABD*40 + BEE*20, excess CCDDEE*(h-40)/2, RRRR*yR/4
for nm in ("AAC", "ABD", "BEE", "CCDDEE", "RRRR"):
    assert tuple(nm.count(k) for k in keys) in rows, nm
def decomp(hh, yR):
    parts = {"AAC": 40, "ABD": 40, "BEE": 20, "CCDDEE": (hh - 40) / 2, "RRRR": yR / 4}
    return {k: sum(c * nm.count(k) for nm, c in parts.items()) for k in keys}, min(parts.values())
for hh, yR in ((Fr(40), Fr(0)), (Fr(401, 10), Fr(1, 10**6)), (Fr(50), Fr(3))):
    y, cmin = decomp(hh, yR)
    assert y == {"A": 120, "B": 60, "C": hh, "D": hh, "E": hh, "R": yR} and cmin >= 0
_, cmin = decomp(Fr(399, 10), Fr(0))
ok(cmin < 0, "nonnegative decomposition for all h>=40, yR>=0 (symbolic in h, yR); control h=39.9 gives a negative coefficient")

# --------------------------------------------------- C. w0 balanced (controls)
print("C. w0 balanced: numeric controls for the hand proof in the record")
def w0(beta, c1=17 / 8, c2=0.5):
    q = np.tan(beta / 2)
    return np.minimum(2, np.minimum(c2 * q, -1 + c1 * q))
rng = np.random.default_rng(1)
def worst(f, trials=200000):
    best = 9
    for k in (3, 4, 5):
        x = rng.dirichlet(np.ones(k), trials) * 2 * np.pi        # interior angles summing 2pi
        x = x[(x < np.pi).all(1)]
        best = min(best, f(np.pi - x).sum(1).min())
    return best
print("  min sum w0 over random lists:", worst(w0))
eqpt = 2 * np.arctan(np.array([.25, .25, 15 / 8]))
ok(abs(eqpt.sum() - np.pi) < 1e-12 and abs(w0(eqpt).sum()) < 1e-12, "equality list u=(1/4,1/4,15/8)")
ok(w0(eqpt, c1=2.12).sum() < 0, "control: 17/8 -> 2.12 fails")
nb = np.array([1e-6, np.pi / 2, np.pi / 2 - 1e-6])
ok(w0(nb, c2=0.49).sum() < 0, "control: q/2 -> 0.49q fails near (pi, pi/2, pi/2)")

# ------------------------------------------------- D. Minkowski edge inequality
print("D. sum l tan(beta/2) <= S^2/(3V) on random polytopes (proof: inner parallel bodies, see record)")
worst_ratio = 0
for _ in range(300):
    P = rng.normal(size=(rng.integers(5, 40), 3)) * rng.uniform(.2, 3, 3)
    hh_ = ConvexHull(P)
    tot_ = 0
    for i, nbr in enumerate(hh_.neighbors):
        for j in nbr:
            if j > i:
                sh = set(hh_.simplices[i]) & set(hh_.simplices[j])
                u, v = (P[k] for k in sh)
                cosb = np.clip(hh_.equations[i][:3] @ hh_.equations[j][:3], -1, 1)
                tot_ += np.linalg.norm(u - v) * np.tan(np.arccos(cosb) / 2)
    worst_ratio = max(worst_ratio, tot_ * 3 * hh_.volume / hh_.area**2)
ok(worst_ratio <= 1 + 1e-9, f"max ratio {worst_ratio:.4f} (cube gives exactly 1)")

# --------------------------------------- E. demand polynomials (exact Sturm)
print("E. threshold polynomials: exact real-root counting (sympy)")
Sx = sp.Symbol('S')
PIL = sp.Rational(314159265358, 10**11); S3L = sp.Rational(17320508075, 10**10)
assert PIL < sp.pi and S3L < sp.sqrt(3)
segs = [("4.8359", "4.907", "1.007069", ".6894"), ("4.907", "4.910", "1.0065", ".6894"),
        ("4.910", "5.0393", "1", ".5742")]
def certify(m, segs=segs, verbose=True):
    good = True
    for lo, hi, Bc, Qc in segs:
        lo, hi, Bc, Qc = map(sp.Rational, (lo, hi, Bc, Qc))
        rr = ZQ - Sx
        for name, T in (("110r", 110 * rr), ("quad", (m * rr + ZQ) ** 2 / (6 * m))):
            G0 = sp.Rational(17, 24) * Sx**2 + T
            X = G0**4; Y = 2 * S3L * Bc * Sx * G0**2 + 12 * Qc * Sx**2
            P1 = sp.Poly(sp.expand(X - 2 * Y), Sx)
            P2 = sp.Poly(sp.expand(36 * PIL * X * (X - Y) - Sx**3 * (X - 2 * Y) ** 2), Sx)
            mid = (lo + hi) / 2
            r1, r2 = P1.count_roots(lo, hi), P2.count_roots(lo, hi)
            g = r1 == 0 and r2 == 0 and P1.eval(mid) > 0 and P2.eval(mid) > 0
            good &= g
            if verbose:
                print(f"   [{lo},{hi}] {name}: roots in interval {r1},{r2}  positive={g}")
    return good
ok(certify(5950), "m=5950: both polynomials positive on all three closed segments")
ok(not certify(5951, verbose=False), "control: m=5951 fails")
bad = [(s[0], s[1], s[2], s[3]) for s in segs]; bad[0] = (bad[0][0], bad[0][1], "1.006", bad[0][3])
ok(not certify(5950, segs=bad, verbose=False), "control: B 1.007069 -> 1.006 on first segment fails")
fl = (ZQ + sp.Rational(1, 20)) ** 2 / (6 * sp.Rational(1, 20))
ok(fl < 110, f"(Z+.05)^2/(6*.05) = {float(fl):.2f} < 110")

# ------------------------------------- F. example.md weight w and section 4
print("F. example.md: weight w, (E4), (E6)-(E8) arithmetic")
k = 18 / p2; K = k / 4
x_ = (3 + k * cotC - k * cotD) / 3; y_ = 3 - 2 * x_; eps = 2 * x_ - k * cotC
t = (iv.pi - b) / 2
c = k / (1 + iv.cos(t))          # k / (2 cos^2(t/2))
line = lambda u: y_ / 2 + c * (u - t)
C, D, E, F = 2 * a, a + b, (iv.pi + b) / 2, 2 * b
for nm, v in (("x", x_), ("y", y_), ("eps", eps), ("k", k), ("c", c), ("w(pi/2)", line(iv.pi / 2))):
    print(f"   {nm} in {iv.nstr(v, 14)}")
ok(abs(mp.mpf((x_ + y_ - k * cotD - eps).mid)) < 1e-40 and abs(mp.mpf((k * cotE - y_ / 2 - 2 * eps).mid)) < 1e-40, "(E4) identities")
ok(eps.a > 0 and (k / 2 - 2 * eps).a > 0, "eps>0, k/2>2eps")
# balance of w: one negative angle (ext d), q>=2 others; two negatives
ok((y_ + c * (b - a) - x_).a > 0, "one A: q=2 bound exceeds x")
ok((y_ / 2 + c * (iv.pi - t)).a > 0, "bound increasing in q")
ok((y_ + 2 * c * (iv.pi - a - t) - 2 * y_).a > 0, "two negatives, q>=2 others: > 2y")
for u, z in ((C, 2 * x_), (D, x_ + y_), (F, 2 * y_)):
    assert (z - line(iv.pi - u)).a > 0 and z.a > 0
ok((k * (iv.cos(b) / iv.sin(b)) - 2 * eps - 2 * y_).a > 0, "overrides >= line; w(F) <= k cot(F/2) - 2eps")
ok(((iv.pi - C) * 3).a > 2 * iv.pi.b and ((iv.pi - D) * 3).a > 2 * iv.pi.b, "at most two C/D angles per polygon")
wR = line(iv.pi / 2)
ok((iv.mpf('.24') * 4 * (iv.mpf('.702') - K) - iv.mpf('.702')**2).a > 0 and wR.b < .702, "L_i <= .24 U_i^2")
ok((-l * (120 * x_ + 60 * y_) + 180 * l).a > -1e-40, "each P contributes -180 l")
ok((4 * iv.pi / (iv.pi - 2 * a)).b < 5.32, "(E8) constant < 5.32")
ok((3 * (2 * iv.pi) ** (iv.mpf(1) / 3) - Z).a > .49, "prism area >= 3(2pi)^(1/3) > Z+.49")
e1 = 180 * l / (iv.mpf('.24') * iv.mpf('.118')) - 63
ok(e1.a > 1548 and r.b < .118, "e1 > 1548")
Hsum = 180 * l * 13000 / iv.mpf('5.32') - (600 + 63) * 600 / (4 * iv.pi)
ok(Hsum.a > 78000 and (iv.mpf('.702') * 2143 * 2 / 78000).b < .04 and (2 * K * (1548 + Z)).a > .24 * 663, "H1 > 78000 etc.")
for N in (13000, 18107, 18108):
    mg = 180 * l * N - K * (r * N + Z) ** 2 - iv.mpf('.04')
    print(f"   N={N}: 180lN - K(rN+Z)^2 - .04 in {iv.nstr(mg, 14)}")
    assert (mg.a > 0) if N < 18108 else (mg.b < 0)
ok(True, "concave margin positive at 13000 and 18107, negative at 18108")
# --------------- G. float sanity probe of the borrowed single-cell estimate (NOT a proof)
print("G. probe v* >= B p + Q p^2 (kelvin-angle-limit) on near-spherical hulls")
sph = float((36 * iv.pi).b) ** (1 / 3)
def probe(P):
    hh_ = ConvexHull(P); f = (1 / hh_.volume) ** (1 / 3)
    Sa = hh_.area * f**2
    eq = np.round(hh_.equations, 9); lam = 0
    for i, nbr in enumerate(hh_.neighbors):
        for j in nbr:
            if j > i and not np.allclose(eq[i], eq[j]):
                u, v = (P[k] for k in set(hh_.simplices[i]) & set(hh_.simplices[j]))
                lam += np.linalg.norm(u - v) * f
    G = 36 * np.pi / Sa**3; vs = (4 - G - np.sqrt(G * (8 + G))) / 8
    pp = 2 * 3**.5 * Sa / lam**2
    Bc, Qc = (1.007069, .6894) if Sa <= 4.907 else (1.0065, .6894) if Sa <= 4.910 else (1, .5742)
    return Sa, vs / (Bc * pp + Qc * pp**2)
cases = [("zonotope P", pts)]
for n in (30, 60, 100, 200, 400, 800, 1600):
    i = np.arange(n) + .5; th = np.arccos(1 - 2 * i / n); ph = np.pi * (1 + 5**.5) * i
    cases.append((f"Fibonacci {n}", np.c_[np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]))
for n in (50, 200, 1000):
    X = rng.normal(size=(n, 3)); cases.append((f"random sphere {n}", X / np.linalg.norm(X, axis=1)[:, None]))
mn = 9
for nm, P in cases:
    Sa, ratio = probe(P)
    if Sa < 5.0393:
        mn = min(mn, ratio); print(f"   {nm}: S={Sa:.5f}  v*/(Bp+Qp^2)={ratio:.3f}")
ok(mn > 1, "no counterexample among probes (ratio > 1); the estimate itself is not re-proved here")
print("ALL CHECKS PASSED")
