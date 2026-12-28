#!/usr/bin/env python3
"""Standalone exact-rational verifier for a two-endpoint Lennard-Jones witness JSON.

Zero floating-point arithmetic is used in any proof check:
  - All coordinates are exact integer multiples of 1/L (with exact rational a).
  - Every pair (i, j) is checked for (p_i - p_j)^2 >= a^2 via exact integer comparison.
  - Endpoints x1 = (-a/2, 0, 0) and x2 = (+a/2, 0, 0) are verified to satisfy exact
    rational E(x1) <= -1 and E(x2) <= -1 where V(r) = r^-12 - 2*r^-6.
  - A negative control moves x2 inward by 1/L along x and asserts violation >= 1.
"""
import json
import sys
from fractions import Fraction
from pathlib import Path


def load_points(data):
    L = int(data["scale"])
    a = Fraction(str(data["a"]))
    # Scale all coordinates by S = 2 * L * a.denominator so every coordinate and a are exact ints!
    D = a.denominator
    S = 2 * L * D
    a_int = 2 * L * a.numerator
    x1 = (-a_int // 2, 0, 0)
    x2 = (+a_int // 2, 0, 0)
    assert x2[0] - x1[0] == a_int

    mult = 2 * D
    pts = [x1, x2]
    if data.get("mode") == "symmetric":
        for p in data["pos_points"]:
            px, py, pz = int(p[0]) * mult, int(p[1]) * mult, int(p[2]) * mult
            pts.append((px, py, pz))
            pts.append((-px, py, pz))
        for p in data["mid_points"]:
            px, py, pz = 0, int(p[1]) * mult, int(p[2]) * mult
            assert int(p[0]) == 0
            pts.append((px, py, pz))
    else:
        for p in data["free_points"]:
            pts.append((int(p[0]) * mult, int(p[1]) * mult, int(p[2]) * mult))
    return S, a, a_int, pts, mult


def check_exact(data, perturb=False):
    S, a, a_int, pts, mult = load_points(data)
    if perturb:
        x2 = pts[1]
        pts[1] = (x2[0] - mult, x2[1], x2[2])  # move inward by 1/L
    n = len(pts)
    a2_int = a_int * a_int
    violations = 0
    min_d2 = None
    min_pair = None
    for i in range(n):
        xi, yi, zi = pts[i]
        for j in range(i + 1, n):
            dx = xi - pts[j][0]
            dy = yi - pts[j][1]
            dz = zi - pts[j][2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < a2_int:
                violations += 1
            if min_d2 is None or d2 < min_d2:
                min_d2 = d2
                min_pair = (i, j)

    # Exact rational site energies using exact integer sum with Fraction
    S2 = S * S
    def exact_energy(idx):
        xi, yi, zi = pts[idx]
        total = Fraction(0)
        for j in range(n):
            if j == idx:
                continue
            dx = xi - pts[j][0]
            dy = yi - pts[j][1]
            dz = zi - pts[j][2]
            d2_int = dx * dx + dy * dy + dz * dz
            # r^2 = d2_int / S^2  =>  r^-6 = (S^2 / d2_int)^3
            inv_r6 = Fraction(S2, d2_int) ** 3
            total += inv_r6 * (inv_r6 - 2)
        return total

    E1 = exact_energy(0)
    E2 = exact_energy(1)
    # Count how many other atoms have E_i <= -1 (exact check is slow? Only 556*555/2 = 154k pairs; float is fine for summary)
    def fmt_exact_dec(frac, digits=20):
        sign = "-" if frac < 0 else ""
        n_abs = abs(frac.numerator)
        d = frac.denominator
        ip, rem = divmod(n_abs, d)
        fp = (rem * (10 ** digits)) // d
        return f"{sign}{ip}.{fp:0{digits}d}"

    return {
        "n": n,
        "a": str(a),
        "pairs": n * (n - 1) // 2,
        "violations": violations,
        "min_pair": list(min_pair),
        "min_dist2_over_a2": str(Fraction(min_d2, a2_int)),
        "min_dist2_over_a2_float": float(Fraction(min_d2, a2_int)),
        "E1_le_neg1_exact": bool(E1 <= -1),
        "E2_le_neg1_exact": bool(E2 <= -1),
        "E1_eq_E2_exact": bool(E1 == E2),
        "E1_decimal_20": fmt_exact_dec(E1, 20),
        "E2_decimal_20": fmt_exact_dec(E2, 20),
        "E1_lt_neg111_exact": bool(E1 <= Fraction(-111, 100)),
        "E2_lt_neg111_exact": bool(E2 <= Fraction(-111, 100)),
    }


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("witness_two_end_0.729.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    print(f"=== EXACT INTEGER/RATIONAL VERIFICATION: {path.name} ===", flush=True)
    ok = check_exact(data, perturb=False)
    print("Main check:", json.dumps(ok, indent=2), flush=True)
    assert ok["violations"] == 0
    assert ok["E1_le_neg1_exact"] and ok["E2_le_neg1_exact"]
    assert ok["E1_eq_E2_exact"]

    bad = check_exact(data, perturb=True)
    print("Negative control (x2 shifted by -1/L):", json.dumps({
        "violations": bad["violations"],
        "min_dist2_over_a2": bad["min_dist2_over_a2"],
        "min_dist2_over_a2_float": bad["min_dist2_over_a2_float"],
    }, indent=2), flush=True)
    assert bad["violations"] >= 1
    print("ALL EXACT CHECKS & NEGATIVE CONTROL PASSED!", flush=True)


if __name__ == "__main__":
    main()
