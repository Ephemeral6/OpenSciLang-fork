#!/usr/bin/env python3
"""Independent verification of legacy-18313c622f38 (Galileo's Odd Numbers Law:
3 premises + numerical integration counterexample).

Pure Python standard library (fractions, math), single-threaded, zero local paths.
"""

from fractions import Fraction as F
import math


def s_unif(t, v0, a):
    return v0 * t + a * t * t / 2


def increments(bounds, v0, a):
    return [s_unif(bounds[i + 1], v0, a) - s_unif(bounds[i], v0, a) for i in range(len(bounds) - 1)]


def ratios(ds):
    return [str(x / ds[0]) for x in ds]


def integrate(method, steps_per_unit):
    h = F(1, steps_per_unit)
    x = F(0)
    v = F(0)
    a = F(2)
    out = []
    prev_x = F(0)
    for _ in range(4):
        for _ in range(steps_per_unit):
            vn = v + a * h
            if method == "L":
                x += v * h
            elif method == "R":
                x += vn * h
            elif method == "T":
                x += (v + vn) / 2 * h
            v = vn
        out.append(x - prev_x)
        prev_x = x
    return out


def main():
    print("=== POSITIVE CONTROL (ALL 3 PREMISES SATISFIED) ===")
    d_pos1 = increments([0, 1, 2, 3, 4], F(0), F(2))
    d_pos_half = increments([F(i, 2) for i in range(5)], F(0), F(2))
    print(f"  dt=1:   d={[str(x) for x in d_pos1]}, ratios={ratios(d_pos1)}")
    print(f"  dt=1/2: d={[str(x) for x in d_pos_half]}, ratios={ratios(d_pos_half)}")

    print("\n=== COUNTEREXAMPLE A: v0 != 0 ===")
    d_a = increments([0, 1, 2, 3, 4], F(1), F(2))
    d_a2 = increments([1, 2, 3, 4, 5], F(0), F(2))
    print(f"  v0=1, a=2, [0..4]: d={[str(x) for x in d_a]}, ratios={ratios(d_a)}")
    print(f"  v0=0, a=2, [1..5]: d={[str(x) for x in d_a2]}, ratios={ratios(d_a2)}")
    for v0 in (F(1, 10), F(1, 100)):
        dv = increments([0, 1, 2, 3, 4], v0, F(2))
        print(f"  v0={v0}: d={[str(x) for x in dv]}, ratios={ratios(dv)}")
    hits = [str(v0) for v0 in (F(i, 8) for i in range(17)) if (lambda dd: dd[1] / dd[0] == 3)(increments([0, 1, 2], v0, F(2)))]
    print(f"  v0 in {{0, 1/8, ..., 2}} with d2/d1 == 3: {hits}")

    print("\n=== COUNTEREXAMPLE B: UNEQUAL INTERVALS ===")
    for name, b in (("0,1,3", [0, 1, 3]), ("0,1,3,6", [0, 1, 3, 6])):
        db = increments(b, F(0), F(2))
        print(f"  bounds={name}: d={[str(x) for x in db]}, ratios={ratios(db)}")

    print("\n=== COUNTEREXAMPLE C: LINEAR DRAG (g=10, k=1, v0=0) ===")
    g, k = 10.0, 1.0
    s_drag = lambda t: (g / k) * t - (g / (k * k)) * (1.0 - math.exp(-k * t))
    dd = [s_drag(i + 1) - s_drag(i) for i in range(4)]
    print(f"  d1 exact = 10/e = {10.0 / math.e:.12f} (matches s(1): {abs(dd[0] - 10.0 / math.e) < 1e-12})")
    print(f"  d  = {[round(x, 6) for x in dd]}")
    print(f"  ratios = {[round(x / dd[0], 6) for x in dd]}")
    print(f"  monotone increasing: {all(dd[i] < dd[i+1] for i in range(3))}")
    print(f"  rational bound: e < 3 => d1 > 10/3 => 3*d1 > {3 * F(10, 3)} (=10 > d2), 5*d1 > {5 * F(10, 3)} (>10 > d3)")
    # General proof check for all k > 0, dt = 1:
    # d_n(k) = (g/k)[1 - (1 - e^-k)e^{-(n-1)k}/k] -> wait: d_1 = (g/k)[1 - (1-e^-k)/k], d_2 = d_1 + (g/k^2)(1-e^-k)^2
    # d_2/d_1 = 1 + (1-e^-k)^2 / (k - 1 + e^-k). Since f(k) = k - 1 + e^-k has f'(k) = 1 - e^-k,
    # check ratio < 3 strictly across wide k range:
    k_vals = [1e-6, 1e-3, 1e-1, 1.0, 5.0, 50.0, 1000.0]
    k_ok = True
    for kv in k_vals:
        r21 = 1.0 + ((1.0 - math.exp(-kv)) ** 2) / (kv - 1.0 + math.exp(-kv))
        if not (r21 < 3.0):
            k_ok = False
    print(f"  d2/d1 < 3 across k in {k_vals}: {k_ok}")

    print("\n=== COUNTEREXAMPLE D: NUMERICAL INTEGRATION (v0=0, a=2) ===")
    for m in ("L", "R", "T"):
        for n in (1, 4):
            o = integrate(m, n)
            print(f"  method={m}, steps/s={n}: d={[str(x) for x in o]}, ratios={ratios(o) if o[0] != 0 else 'd1=0 (undefined)'}")

    print("\nALL INDEPENDENT CHECKS COMPLETE")


if __name__ == "__main__":
    main()
