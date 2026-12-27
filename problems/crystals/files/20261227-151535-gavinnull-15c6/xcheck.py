"""Exact spacing check and outward-rounded energy of a finite configuration around the origin.

Input JSON: {"d": "<decimal string>", "den": int, "points": [[ix,iy,iz], ...]} with coordinates ix/den.
Checks |x| >= d and |x-y| >= d with integer arithmetic (candidate pairs from a k-d tree at 1.001 d),
then encloses S = sum V(|x|), V(r)=r^-12-2r^-6, with Decimal (60 digits, floor/ceiling per operation).
usage: python xcheck.py FILE [--d D]
"""
import json, sys
from fractions import Fraction
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING
import numpy as np
from scipy.spatial import cKDTree


def main():
    a = sys.argv[1:]
    cfg = json.load(open(a[0]))
    dstr = a[a.index("--d") + 1] if "--d" in a else str(cfg["d"])
    d = Fraction(dstr)
    den = int(cfg["den"])
    P = [tuple(int(v) for v in p) for p in cfg["points"]]
    n = len(P)
    assert len(set(P)) == n and (0, 0, 0) not in P
    D2 = d * d * den * den                       # threshold for integer squared distances
    r2 = [x * x + y * y + z * z for x, y, z in P]
    okc = all(v >= D2 for v in r2)
    minr2 = min(r2)
    X = np.array(P, dtype=np.float64)
    pairs = cKDTree(X).query_pairs(float(d) * den * 1.001, output_type="ndarray")
    mind2 = None
    for i, j in pairs:
        p, q = P[i], P[j]
        s = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2
        if mind2 is None or s < mind2:
            mind2 = s
    okp = mind2 is None or mind2 >= D2
    lo = Context(prec=60, rounding=ROUND_FLOOR)
    hi = Context(prec=60, rounding=ROUND_CEILING)
    den2 = Decimal(den * den)
    Slo = Decimal(0); Shi = Decimal(0)
    for v in r2:
        v = Decimal(v)
        # t = 1/r^2 = den^2/v ; V = t^6 - 2 t^3
        tl = lo.divide(den2, v); th = hi.divide(den2, v)
        t3l = lo.power(tl, 3); t3h = hi.power(th, 3)
        Vl = lo.subtract(lo.multiply(t3l, t3l), hi.multiply(2, t3h))
        Vh = hi.subtract(hi.multiply(t3h, t3h), lo.multiply(2, t3l))
        Slo = lo.add(Slo, Vl); Shi = hi.add(Shi, Vh)
    print(f"file={a[0].split('/')[-1]} d={dstr} points={n} candidate_pairs={len(pairs)}")
    print(f"  min|x|/d = {(minr2 ** 0.5) / (float(d) * den):.7f}"
          f"  min pair/d = {(mind2 ** 0.5) / (float(d) * den):.7f}  spacing_ok={okc and okp}")
    print(f"  S in [{lo.quantize(Slo, Decimal('1e-12'))}, {hi.quantize(Shi, Decimal('1e-12'))}]  S/2 <= {hi.quantize(Shi / 2, Decimal('1e-10'))}")


if __name__ == "__main__":
    main()
