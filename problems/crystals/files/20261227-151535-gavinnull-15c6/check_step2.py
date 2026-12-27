"""Own check of the record's 0.9822 point set (data file step2.dat only; the record's programs are not used).
Core: 574 integer triples / 1e10. Outer: ideal HCP X (in-plane edge 1, layer spacing sqrt(2/3)),
12|X|^2 = q in (256, 12*48^2], mapped to (a + h/|X|) X.  V(r)=r^-12-2r^-6, S = sum V(|x|).
Spacing: exact integers for core/origin, float filter + 50-digit mpmath for core-outer, lemma for outer-outer.
usage: python check_step2.py step2.dat
"""
import sys, math
from fractions import Fraction
import numpy as np
import mpmath as mp

mp.mp.dps = 50
L = open(sys.argv[1]).read().split("\n")
A, Hh, Q = map(int, L[0].split())
a = mp.mpf(A) / 10**9; h = mp.mpf(Hh) / 10**9
core = [tuple(map(int, s.split())) for s in L[1:] if s.strip()]
assert len(core) == 574
D = 10**10
dmin = Fraction(9822, 10000)
# core-origin and core-core, exact
c2 = [x * x + y * y + z * z for x, y, z in core]
m0 = min(c2)
mcc = min((p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2 for i, p in enumerate(core) for q in core[i+1:])
print("min |core|^2 =", Fraction(m0, D*D) * 1.0, " min core-core^2 =", mp.mpf(mcc) / D**2, " exact:", mcc, "/1e20")
print("core spacing >= 0.9822:", Fraction(min(m0, mcc), D*D) >= dmin**2)
rmax_core = max(math.sqrt(v) for v in c2) / D
# outer: ideal HCP, integer q
Rref = 48
n = Rref + 3
outer = {}            # q -> multiplicity
near = []             # (i,j,k) with q <= 12*7^2 for core-outer pair check
for k in range(-int(Rref / math.sqrt(2/3)) - 2, int(Rref / math.sqrt(2/3)) + 3):
    e = k % 2
    for j in range(-2 * n, 2 * n + 1):
        v = 3 * j + e
        for i in range(-2 * n, 2 * n + 1):
            u = 2 * i + j + e
            q = 3 * u * u + v * v + 8 * k * k
            if 256 < q <= 12 * Rref**2:
                outer[q] = outer.get(q, 0) + 1
                if q <= 12 * 49:
                    near.append((u, v, k, q))
Nout = sum(outer.values())
print("outer points:", Nout, " core max radius:", rmax_core, " min outer radius:", float(a * mp.sqrt(mp.mpf(min(outer)) / 12) + h))
# core-outer
C = np.array(core, dtype=np.float64) / D
best = None
for (u, v, k, q) in near:
    s = (a + h / mp.sqrt(mp.mpf(q) / 12))
    X = [s * mp.mpf(u) / 2, s * mp.mpf(v) / mp.sqrt(12), s * k * mp.sqrt(mp.mpf(2) / 3)]
    xf = np.array([float(t) for t in X])
    dd = np.sum((C - xf) ** 2, 1)
    for idx in np.nonzero(dd < 1.0)[0]:
        p = core[idx]
        d2 = sum((mp.mpf(p[t]) / D - X[t]) ** 2 for t in range(3))
        if best is None or d2 < best:
            best = d2
print("min core-outer^2 =", mp.nstr(best, 25), " >= 0.9822^2:", best >= mp.mpf(dmin.numerator)**2 / dmin.denominator**2)
print("far outer (ref radius > 7) to core >= ", float(a * 7 + h) - rmax_core)
print("outer-outer spacing >= a =", mp.nstr(a, 12), "(ideal HCP scaled by a, then equal radial shift)")
# energy
V = lambda r2: r2 ** -6 - 2 * r2 ** -3
items = [(mp.mpf(v) / D**2, 1) for v in c2] + [((a * mp.sqrt(mp.mpf(q) / 12) + h) ** 2, m) for q, m in outer.items()]
S = mp.fsum(m * V(r2) for r2, m in items)
print("S/2 =", mp.nstr(S / 2, 22), " (N =", len(core) + Nout, ")")
items.sort(key=lambda t: t[0])
for N in (171846, 171847):
    acc = mp.mpf(0); cnt = 0
    for r2, m in items:
        take = min(m, N - cnt)
        acc += take * V(r2); cnt += take
        if cnt == N:
            break
    print(f"first {N} neighbours by radius: S/2 = {mp.nstr(acc / 2, 20)}")
