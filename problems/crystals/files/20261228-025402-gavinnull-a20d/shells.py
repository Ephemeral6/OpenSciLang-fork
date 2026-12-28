"""Independent rebuild of the shell-displaced FCC witnesses (6cd9 section 3).

Points: z in Z^3 with even coordinate sum, q = |z|^2/2 in [1, Q], placed at
(d0 + h*m_q) * z / sqrt(2); plus the origin.  m_1 = 1,
m_q = max({0} U {m_p (q-p-1)/(q-p+1) : p<q nonempty, (q-p-1)^2 <= 4p}).
Spacing: full all-pairs float64 scan (no tree), exact integer recheck of every
pair with d^2 < d0^2 + 1e-6.  Energy: exact Fractions, V = s^-6 - 2 s^-3.
Usage: python -I shells.py [W1 W2 W3 W2,h=0]   |   python -I shells.py --lean LJWitness.lean
"""
import sys
from fractions import Fraction as F
from math import lcm, isqrt
import numpy as np


def build(Q, d0, h):
    L = isqrt(2 * Q)
    pts = {}
    for a in range(-L, L + 1):
        for b in range(-L, L + 1):
            for c in range(-L, L + 1):
                n = a * a + b * b + c * c
                if (a + b + c) % 2 == 0 and 2 <= n <= 2 * Q:
                    pts.setdefault(n // 2, []).append((a, b, c))
    shells = sorted(pts)
    m = {}
    for q in shells:
        if q == 1:
            m[q] = F(1)
            continue
        cand = [F(0)]
        for p in shells:
            if p >= q:
                break
            if (q - p - 1) ** 2 <= 4 * p:
                cand.append(m[p] * F(q - p - 1, q - p + 1))
        m[q] = max(cand)
    lam = {q: d0 + h * m[q] for q in shells}
    return pts, shells, m, lam


def energy(pts, lam):
    tot = F(0)
    for q, zs in pts.items():
        s = q * lam[q] ** 2
        tot += len(zs) * (s ** -6 - 2 * s ** -3)
    return tot / 2


def spacing(pts, lam, d0):
    D = lcm(*[x.denominator for x in lam.values()], d0.denominator)
    P = [(0, 0, 0)]
    for q in sorted(pts):
        k = lam[q] * D
        assert k.denominator == 1
        k = int(k)
        P += [(k * a, k * b, k * c) for (a, b, c) in pts[q]]
    assert len(set(P)) == len(P)
    X = np.array(P, dtype=np.float64) / (D * 2 ** 0.5)
    thr = float(d0) ** 2 + 1e-6
    near = []
    n = len(X)
    for i in range(n - 1):
        d2 = ((X[i + 1:] - X[i]) ** 2).sum(axis=1)
        for j in np.nonzero(d2 < thr)[0]:
            near.append((i, i + 1 + int(j)))
    # exact: |P-P'|^2 / (2 D^2) vs d0^2
    bound = 2 * D * D * d0 ** 2
    minsq = None
    ties = 0
    for i, j in near:
        s = sum((P[i][t] - P[j][t]) ** 2 for t in range(3))
        assert s >= bound, (i, j)
        r = F(s, 2 * D * D)
        if minsq is None or r < minsq:
            minsq = r
        ties += (r == d0 ** 2)
    cmin = min(q * lam[q] ** 2 for q in pts)
    return D, n, len(near), minsq, ties, cmin


CASES = [("W1", 15, F("0.972"), F("0.021")),
         ("W2", 220, F("0.981"), F("0.013")),
         ("W3", 220, F("0.970"), F("0.023")),
         ("W2,h=0", 220, F("0.981"), F(0))]


def compare_lean(path):
    """Read D_i, kL_i, thr_i of LJWitness.lean as text and compare with the rebuild."""
    import re
    src = open(path).read()

    def grab(name):
        return re.search(r"def %s : [^=]*:= (.*)" % name, src).group(1).strip()

    for tag, (name, Q, d0, h) in zip("123", CASES):
        D = int(grab("D" + tag))
        kL = [(int(a), int(b)) for a, b in re.findall(r"\((\d+), (\d+)\)", grab("kL" + tag))]
        thr = int(grab("thr" + tag))
        pts, shells, m, lam = build(Q, d0, h)
        ok = [q for q, _ in kL] == shells and all(F(k) == lam[q] * D for q, k in kL)
        print(f"{name}: Lean D={D} entries={len(kL)} table==D*lambda_q: {ok} "
              f"thr==2D^2d0^2: {thr == 2 * D * D * d0 * d0}")


def main():
    if sys.argv[1:2] == ["--lean"]:
        compare_lean(sys.argv[2])
        return
    only = sys.argv[1:]
    for name, Q, d0, h in CASES:
        if only and name not in only:
            continue
        pts, shells, m, lam = build(Q, d0, h)
        nb = sum(len(v) for v in pts.values())
        e = energy(pts, lam)
        print(f"{name}: Q={Q} d0={d0} h={h} shells={len(shells)} neighbours={nb}")
        print(f"  m_1..m_6 = {[str(m[q]) for q in shells[:6]]}")
        print(f"  S/2 = {e.numerator * 10**18 // e.denominator / 10**18!r} (floor 1e-18)")
        print(f"  S/2 < -8.617: {e < F('-8.617')}; S/2 < -8.6226: {e < F('-8.6226')}")
        if name.endswith("h=0"):
            continue
        D, n, nn, minsq, ties, cmin = spacing(pts, lam, d0)
        print(f"  D={D} points={n} near_pairs={nn} min_d2={minsq}={float(minsq)} "
              f"ties_at_d0={ties} centre_min_d2={cmin}={float(cmin)}")
        print(f"  min_d2 == d0^2: {minsq == d0**2}")


if __name__ == "__main__":
    main()
