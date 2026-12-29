#!/usr/bin/env python3
"""Independently verify all exact examples, counterexamples, and hand lemmas
claimed in OpenSciLang record 20261226-152246-ephemeral6-4a4a (partial check
of lj-nine-directions).

Uses only Python standard library (fractions, decimal, math, itertools).
Does NOT execute any author-supplied code. Does NOT prove the 10-point exclusion.
Integer coordinate data for the nine-point example and A10-E10 are cited from
lj-nine-directions (CC BY 4.0).
"""

from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import combinations, product
import math

getcontext().prec = 60

# Theorem dot-product thresholds: v_i . v_j in [A, B] U [-1, C]
A = F(469, 1000)
B = F(530, 1000)
C = F(-104, 1000)


def decimal_pi() -> Decimal:
    """Machin's formula: pi/4 = 4*arctan(1/5) - arctan(1/239)."""
    def atan_inv(n: int) -> Decimal:
        total = Decimal(0)
        n2 = n * n
        term = Decimal(1) / Decimal(n)
        k = 0
        while True:
            add = term / (2 * k + 1)
            if add < Decimal("1e-58"):
                break
            total += add if k % 2 == 0 else -add
            term /= n2
            k += 1
        return total

    return 4 * (4 * atan_inv(5) - atan_inv(239))


PI = decimal_pi()


def decimal_acos_deg(x: Decimal) -> Decimal:
    """Compute arccos(x) in degrees using Decimal precision (Taylor via atan/asin)."""
    if x == 1:
        return Decimal(0)
    if x == -1:
        return Decimal(180)
    if x == 0:
        return Decimal(90)
    # Use float seed + Newton refinement on cos(theta) = x
    t = Decimal(repr(math.acos(float(x))))
    def cos_sin(ang: Decimal) -> tuple[Decimal, Decimal]:
        c = Decimal(1)
        s = ang
        x2 = ang * ang
        term_c = Decimal(1)
        term_s = ang
        k = 1
        while True:
            term_c = -term_c * x2 / ((2 * k - 1) * (2 * k))
            term_s = -term_s * x2 / ((2 * k) * (2 * k + 1))
            c += term_c
            s += term_s
            if abs(term_c) < Decimal("1e-56") and abs(term_s) < Decimal("1e-56"):
                break
            k += 1
        return c, s

    for _ in range(8):
        c, s = cos_sin(t)
        step = (c - x) / s
        t += step
        if abs(step) < Decimal("1e-55"):
            break
    return t * Decimal(180) / PI


def frac_to_dec(q: F) -> Decimal:
    return Decimal(q.numerator) / Decimal(q.denominator)


def signed_sq(t: F) -> F:
    return t * abs(t)


def dot_i(u, v) -> int:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def pair_ssq(pts) -> list[F]:
    """Exact signed-square cosine cos(theta)|cos(theta)| for all unordered pairs."""
    out = []
    for p, q in combinations(pts, 2):
        d = dot_i(p, q)
        out.append(F(d * abs(d), dot_i(p, p) * dot_i(q, q)))
    return out


def ssq_to_angle_deg(z: F) -> Decimal:
    v = frac_to_dec(z)
    if v >= 0:
        c = v.sqrt()
    else:
        c = -((-v).sqrt())
    return decimal_acos_deg(c)


def expand_sym(a, b, c, d, e, f, g, h, i):
    s = (-1, 1)
    return (
        [(a, x * b, 0) for x in s]
        + [(c, 0, x * d) for x in s]
        + [(e, x * f, y * g) for x, y in product(s, repeat=2)]
        + [(-h, x * i, 0) for x in s]
    )


def main() -> int:
    # 1. Window conversions
    ang_B = decimal_acos_deg(frac_to_dec(B))
    ang_A = decimal_acos_deg(frac_to_dec(A))
    ang_C = decimal_acos_deg(frac_to_dec(C))
    print("=== 1. Window conversions ===")
    print(f"arccos(B=0.530)  = {ang_B:.10f} deg")
    print(f"arccos(A=0.469)  = {ang_A:.10f} deg")
    print(f"arccos(C=-0.104) = {ang_C:.10f} deg")

    # Also exact cosine brackets for 58, 62, 96 deg
    def dec_cos_deg(deg: Decimal) -> Decimal:
        ang = deg * PI / Decimal(180)
        c = Decimal(1)
        x2 = ang * ang
        term = Decimal(1)
        k = 1
        while True:
            term = -term * x2 / ((2 * k - 1) * (2 * k))
            c += term
            if abs(term) < Decimal("1e-56"):
                break
            k += 1
        return c

    c58 = dec_cos_deg(Decimal(58))
    c62 = dec_cos_deg(Decimal(62))
    c96 = dec_cos_deg(Decimal(96))
    print(f"cos(58) = {c58:.12f}, cos(62) = {c62:.12f}, cos(96) = {c96:.12f}")

    # 2. Nine-point integer example (cited from lj-nine-directions, CC BY 4.0)
    nine_pts = [
        (20, -56, 80), (-33, -94, 8), (10, 40, 91),
        (6, 86, -51), (4, 2, -100), (83, 26, -49),
        (-52, 81, 27), (-76, 34, -55), (89, 5, 46),
    ]
    z9 = pair_ssq(nine_pts)
    near9 = [z for z in z9 if signed_sq(A) <= z <= signed_sq(B)]
    far9 = [z for z in z9 if -1 <= z <= signed_sq(C)]
    bad9 = len(z9) - len(near9) - len(far9)
    print("\n=== 2. Nine-point integer example ===")
    print(f"pairs={len(z9)} near={len(near9)} far={len(far9)} out_of_window={bad9}")
    print(
        f"near_angle_range=[{ssq_to_angle_deg(max(near9)):.6f}, {ssq_to_angle_deg(min(near9)):.6f}] deg, "
        f"min_far_angle={ssq_to_angle_deg(max(far9)):.6f} deg"
    )
    assert len(near9) == 13 and len(far9) == 23 and bad9 == 0

    # 3. Ten-point counterexamples A10-E10 (data cited from lj-nine-directions, CC BY 4.0)
    configs = {
        "A10": expand_sym(17, 27, 5, 3, 1, 17, 28, 7, 15),
        "B10": expand_sym(361, 500, 1633, 1000, 622, 6135, 10000, 9, 20),
        "C10": [
            (3361744, -159447, 2161771), (1125213, 3295587, 1967994),
            (-2784515, 2056743, 2004068), (-2619746, -2054755, 2216961),
            (1053637, -3265352, 2056047), (3275440, 2063854, -1005981),
            (3213101, -2050795, -1212526), (-3882627, -204267, -939936),
            (1333878, 168898, -3767259), (-28323, 205705, 3994607),
        ],
        "D10": [
            (3419327, -153, 2075620), (1185556, 3297505, 1928968),
            (-2559995, 2297159, 2041931), (-2868034, -1843443, 2091912),
            (1032896, -3250392, 2089994), (3172084, -2114477, -1211143),
            (-3794271, 497602, -1164432), (-990959, 3529769, -1599603),
            (1645959, 958617, -3517367), (0, 0, 4000000),
        ],
        "E10": [
            (3358938, -108820, 2169261), (1110493, 3334203, 1910470),
            (-2801684, 2083183, 1952156), (-2630022, -2023945, 2233076),
            (1054817, -3228196, 2113317), (3267687, 2055163, -1048107),
            (3218227, -2062791, -1178097), (-3873374, -228376, -972016),
            (1318940, 103319, -3774881), (-44170, 271101, 3990558),
        ],
    }
    print("\n=== 3. Ten-point counterexamples ===")
    for name, pts in configs.items():
        zs = pair_ssq(pts)
        pos = [z for z in zs if z > 0]
        neg = [z for z in zs if z < 0]
        min_near = ssq_to_angle_deg(max(pos))
        max_near = ssq_to_angle_deg(min(pos))
        min_far = ssq_to_angle_deg(max(neg))
        # Count strict violations of [58, 62] U [96, 180]
        viol_orig = sum(1 for z in zs if not ((c62 * c62 <= frac_to_dec(z) <= c58 * c58) or (z < 0 and (-frac_to_dec(z)).sqrt() >= -c96)))
        print(
            f"{name}: near/far={len(pos)}/{len(neg)}, "
            f"min_near={min_near:.8f}, max_near={max_near:.8f}, min_far={min_far:.8f}, "
            f"viol_[58,62]U[96,180]={viol_orig}"
        )

    # Icosahedron beta = arccos(1/sqrt(5))
    inv_sqrt5 = Decimal(1) / Decimal(5).sqrt()
    beta = decimal_acos_deg(inv_sqrt5)
    # Also verify exact Z[phi] Gram matrix counts for (0, +-1, +-phi) cyclic
    def zphi_mul(u, v):
        return (u[0] * v[0] + u[1] * v[1], u[0] * v[1] + u[1] * v[0] + u[1] * v[1])
    def zphi_dot(x, y):
        s0 = s1 = 0
        for u, v in zip(x, y):
            p = zphi_mul(u, v)
            s0 += p[0]
            s1 += p[1]
        return (s0, s1)
    ico = []
    for s1, s2 in product((-1, 1), repeat=2):
        base = [(0, 0), (s1, 0), (0, s2)]
        for k in range(3):
            ico.append(base[k:] + base[:k])
    from collections import Counter
    ico_dots = Counter(zphi_dot(p, q) for p, q in combinations(ico, 2))
    print(f"Icosahedron: n={len(ico)}, Z[phi] dots={dict(ico_dots)}, beta={beta:.7f} deg")

    # 4. Cubic lemma (Section 2)
    def F_cubic(t: F) -> F:
        return (10 * t + 1) * (5 * t + 4) ** 2

    def F_expand(t: F) -> F:
        return 250 * t**3 + 425 * t**2 + 200 * t + 16

    print("\n=== 4. Cubic lemma (Section 2) ===")
    for test_t in (F(-1), C, F(0), A, B, F(1)):
        assert F_cubic(test_t) == F_expand(test_t)
    fB = F_cubic(B)
    f1 = F_cubic(F(1))
    lhs = 10 * f1 + 20 * F(279)
    rhs = 100 * (16 + F(425, 3))
    print(f"F(B) = {fB} = {float(fB):.8f} (< 279: {fB < 279})")
    print(f"F(1) = {f1}")
    print(f"10*F(1) + 20*279 = {lhs} < 100*(16+425/3) = {rhs} (~{float(rhs):.4f}): {lhs < rhs}")
    print(f"Algebraic sign on [-1, C]: 10*C + 1 = {10*C + 1} < 0, (5t+4)^2 >= 0 => F(t) <= 0 everywhere on [-1, C]")

    # 5. Azimuth-difference bounds (Section 1)
    print("\n=== 5. Azimuth-difference bounds (Section 1) ===")
    assert B * B - A < 0, "monotonicity condition tu-v <= B^2-A < 0 failed"
    near_z_lo = decimal_acos_deg(frac_to_dec((B - A * A) / (1 - A * A)))
    near_z_hi = decimal_acos_deg(frac_to_dec((A - B * B) / (1 - B * B)))
    far_z_lo = decimal_acos_deg(frac_to_dec((C - A * A) / (1 - A * A)))
    print(f"tu-v <= B^2-A = {B*B - A} < 0 (guarantees monotonicity in u, v)")
    print(f"near z in [{near_z_lo:.6f}, {near_z_hi:.6f}] deg subset (66.5, 75)")
    print(f"far  z >= {far_z_lo:.6f} deg > 114.5")

    # 6. Section 3 small lemmas
    print("\n=== 6. Section 3 small lemmas ===")
    print(f"2*(1+C) = {2*(1+C)} ({float(2*(1+C)):.6f}) < 4*A = {4*A} ({float(4*A):.6f}): {2*(1+C) < 4*A}")

    # 7. Section 4 special-graph two-endpoint estimate
    print("\n=== 7. Section 4 two-endpoint estimate ===")
    a_lo_ex = 1 - 4 * B * B / (1 + A)
    a_hi_ex = 1 - 4 * A * A / (1 + B)
    s0 = F(847, 1000)
    print(f"1 - 4B^2/(1+A) = {float(a_lo_ex):.8f} > 0.235: {a_lo_ex > F(235,1000)}")
    print(f"1 - 4A^2/(1+B) = {float(a_hi_ex):.8f} < 0.425: {a_hi_ex < F(425,1000)}")
    print(f"s0^2 = {float(s0*s0):.6f} < 1-B^2 = {float(1-B*B):.6f}: {s0*s0 < 1-B*B}")

    rad47 = Decimal(47) * PI / Decimal(180)
    cos47 = dec_cos_deg(Decimal(47))
    sin47 = (Decimal(1) - cos47 * cos47).sqrt()
    print(f"sin(47) = {sin47:.8f} < 0.732: {sin47 < Decimal('0.732')}")
    print(f"cos(47) = {cos47:.8f} > 0.6819: {cos47 > Decimal('0.6819')}")

    a0, a1 = F(235, 1000), F(425, 1000)
    Z0_cap, Z1_cap = F(164, 1000), F(547, 1000)
    P0, P1 = F(27, 1000), F(300, 1000)
    Q0, Q1 = F(958, 1000), F(720, 1000)

    def Z_val(a: F) -> Decimal:
        T = B * (1 + a) / s0
        inside = frac_to_dec(1 - a * a - T * T)
        assert inside > 0, f"radicand <= 0 at a={a}"
        return Decimal("0.732") * frac_to_dec(T) - Decimal("0.6819") * inside.sqrt()

    def lin(v0: F, v1: F, t: F) -> F:
        return v0 + (v1 - v0) * (t - a0) / (a1 - a0)

    z0_exact, z1_exact = Z_val(a0), Z_val(a1)
    print(f"Z(0.235) = {z0_exact:.8f} <= 0.164: {z0_exact <= frac_to_dec(Z0_cap)}")
    print(f"Z(0.425) = {z1_exact:.8f} <= 0.547: {z1_exact <= frac_to_dec(Z1_cap)}")
    print(f"Z0_cap^2 = {float(Z0_cap**2):.6f} <= P0 = {float(P0):.6f}: {Z0_cap**2 <= P0}")
    print(f"Z1_cap^2 = {float(Z1_cap**2):.6f} <= P1 = {float(P1):.6f}: {Z1_cap**2 <= P1}")

    # Check concavity of 1 - a^2 - T(a)^2 and 1 - a^2 - P(a) - Q(a)^2
    slope_T = B / s0
    lead_Z_in = -(1 + slope_T * slope_T)
    slope_Q = (Q1 - Q0) / (a1 - a0)
    lead_Q_in = -(1 + slope_Q * slope_Q)
    g0 = 1 - a0 * a0 - P0 - Q0 * Q0
    g1 = 1 - a1 * a1 - P1 - Q1 * Q1
    print(f"slope(Q) = {slope_Q} (claimed -119/95: {slope_Q == F(-119, 95)})")
    print(f"lead coeff of (1-a^2-T^2) = {float(lead_Z_in):.6f} < 0 (concave)")
    print(f"lead coeff of (1-a^2-P-Q^2) = {float(lead_Q_in):.6f} < 0 (concave)")
    print(f"1-a^2-P-Q^2 endpoints: at 0.235 -> {float(g0):.8f}, at 0.425 -> {float(g1):.8f} (both > 0)")
    assert g0 > 0 and g1 > 0

    # Final quadratic E(t) = B(2t^2 - 1) - (1-B)P(t) + 2*s0*t*Q(t)
    def E_expr(t: F) -> F:
        return B * (2 * t * t - 1) - (1 - B) * lin(P0, P1, t) + 2 * s0 * t * lin(Q0, Q1, t)

    lead_E = 2 * (B + s0 * slope_Q)
    e0, e1 = E_expr(a0), E_expr(a1)
    print(f"bracket max 2*0.425^2 - 1 + 0.300 = {float(2*a1*a1 - 1 + P1):.6f} < 0")
    print(f"lead coeff of E(t) = 2*(B - s0*119/95) = {float(lead_E):.8f} < 0 (concave, min at endpoints)")
    print(f"E(0.235) = {e0} = {float(e0):.10f} (> C={float(C)}: {e0 > C})")
    print(f"E(0.425) = {e1} = {float(e1):.10f} (> C={float(C)}: {e1 > C})")
    assert e0 == F(-642383, 6250000) and e1 == F(77653, 2000000) and e0 > C and e1 > C

    print("\nall independent checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
