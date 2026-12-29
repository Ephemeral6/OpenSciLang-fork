"""Independent exact-arithmetic and graph-audit verification for
crystals/20261226-135129-gavinnull-e861 (verification of lj-nine-directions).

Checks performed (single-threaded, pure stdlib + mpmath + networkx):
1. Local azimuthal lemmas (exact Fraction + rational pi/Taylor cos bounds).
2. Cubic bound F(t)=(10t+1)(5t+4)^2 giving near-edge lower bound >= 13.
3. Exact rational & mpmath interval checks for the 9-point integer example
   and A10-E10 (integer rays taken from lj-nine-directions/files/directions.py,
   CC BY 4.0) plus positive and negative controls.
4. Section 4 two-star lemma inequalities (all exact Fraction).
5. Section 6 36-row shell check using lj-neighbor-shell/files/data.json
   (CC BY 4.0) and negative control 1.0003399a.
6. Section 7 chord factors and example instance six conditions.
7. Independent enumeration of admissible graphs for n=2..8 (and full audit of
   graphs10.txt / graphs216.txt: hereditary rules, isomorphism uniqueness,
   degree distribution, cubic filter, unique two-star graph 361).
8. Output log integrity check for stn_366.txt and caps_216.txt.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import factorial
from pathlib import Path
import re
import sys

import mpmath as mp
import networkx as nx

# Exact rational window
A = F(469, 1000)
B = F(530, 1000)
C = F(-104, 1000)


def pi_bounds():
    """Exact rational bounds 333/106 < pi < 355/113 (Archimedes/Zu Chongzhi)."""
    # Verify via Machin formula with alternating Taylor series bounds
    def atan_inv(n, terms=12):
        s = sum(F((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(terms))
        hi = s if terms % 2 == 1 else s + F(1, (2 * terms + 1) * n ** (2 * terms + 1))
        lo = s if terms % 2 == 0 else s - F(1, (2 * terms + 1) * n ** (2 * terms + 1))
        return lo, hi

    l5, u5 = atan_inv(5, 18)
    l239, u239 = atan_inv(239, 10)
    pi_lo = 16 * l5 - 4 * u239
    pi_hi = 16 * u5 - 4 * l239
    assert F(333, 106) < pi_lo < pi_hi < F(355, 113)
    return pi_lo, pi_hi


def cos_deg_bounds(deg, pi_lo, pi_hi, terms=12):
    """Exact rational interval for cos(deg) using alternating Taylor series."""
    assert 0 <= deg <= 180
    x_lo = F(deg, 180) * pi_lo
    x_hi = F(deg, 180) * pi_hi

    def taylor(x, n):
        return sum(F((-1) ** k, factorial(2 * k)) * x ** (2 * k) for k in range(n))

    # cos decreases on [0, pi]; for alternating series with |x|<pi<=4,
    # terms decrease in magnitude once 2n > 4 (so n >= 3).
    # For safety use terms >= 12 where (4^(2*terms)/(2*terms)!) is tiny.
    even_n = terms if terms % 2 == 0 else terms + 1
    odd_n = even_n + 1
    # cos(x_hi) <= cos(x) <= cos(x_lo)
    # odd_n ends with + term => upper bound; even_n ends with - term => lower bound
    # Verify remainder monotonicity term_k+1 < term_k for x <= pi_hi < 3.15
    assert x_hi ** 2 < (2 * even_n + 1) * (2 * even_n + 2)
    c_lo = taylor(x_hi, even_n)
    c_hi = taylor(x_lo, odd_n)
    assert c_lo <= c_hi
    return c_lo, c_hi


def check_local_lemmas():
    print("=== 1. Local azimuthal lemmas & cubic bound ===")
    pi_lo, pi_hi = pi_bounds()
    c1 = (B - A * A) / (1 - A * A)
    c2 = (A - B * B) / (1 - B * B)
    c3 = (C - A * A) / (1 - A * A)
    assert c1 == F(310039, 780039), c1
    assert c2 == F(1881, 7191), c2
    assert c3 == F(-323961, 780039), c3
    assert c1 + c3 == F(-13922, 780039) < 0
    assert B * B - A < 0, "monotonicity condition tu - v <= B^2 - A < 0"

    cos66_lo, cos66_hi = cos_deg_bounds(66, pi_lo, pi_hi)
    cos100_lo, cos100_hi = cos_deg_bounds(100, pi_lo, pi_hi)
    assert c1 < cos66_lo, (float(c1), float(cos66_lo))
    assert c2 > 0
    assert c3 < cos100_lo, (float(c3), float(cos100_lo))
    # Stronger bounds mentioned in lj-nine-directions
    cos665_lo, _ = cos_deg_bounds(F(133, 2), pi_lo, pi_hi)
    _, cos75_hi = cos_deg_bounds(75, pi_lo, pi_hi)
    cos1145_lo, _ = cos_deg_bounds(F(229, 2), pi_lo, pi_hi)
    assert c1 < cos665_lo and c2 > cos75_hi and c3 < cos1145_lo
    # No chordless C4: 2(1+C) < 4A
    assert 2 * (1 + C) == F(1792, 1000) < F(1876, 1000) == 4 * A

    # Cubic bound F(t) = (10t+1)(5t+4)^2
    def Fcub(t):
        return (10 * t + 1) * (5 * t + 4) ** 2

    # Check F(t) <= 0 on [-1, C] (since 10t+1 <= -0.04 < 0 and (5t+4)^2 >= 0)
    assert 10 * C + 1 < 0
    # Check F'(t) = 10(5t+4)^2 + 10(10t+1)(5t+4) = 10(5t+4)(15t+5) > 0 on [A, B]
    assert 5 * A + 4 > 0 and 15 * A + 5 > 0
    # Ordered sum bound: 10*F(1) + 2*E*F(B) >= 100*(16 + 425/3)
    rhs = 100 * (16 + F(425, 3))
    e_lb = (rhs - 10 * Fcub(1)) / (2 * Fcub(B))
    print(f"c1={float(c1):.12f} < cos(66)={float(cos66_lo):.12f}")
    print(f"c2={float(c2):.12f} > 0; c3={float(c3):.12f} < cos(100)={float(cos100_lo):.12f}")
    print(f"c1+c3={c1+c3} < 0; 2(1+C)={float(2*(1+C)):.3f} < 4A={float(4*A):.3f}")
    print(f"cubic near-edge lower bound: {float(e_lb):.6f} => >= 13")
    assert 12 < e_lb < 13
    # Verify negative control: B^2 < A fails if B=0.7
    assert not (F(7, 10) ** 2 - A < 0)
    print("PASS: local lemmas & cubic bound (with negative control)")


def signed_sq(t):
    return t * abs(t)


def family(a, b, c, d, e, f, g, h, i):
    signs = (-1, 1)
    return (
        [(a, s * b, 0) for s in signs]
        + [(c, 0, s * d) for s in signs]
        + [(e, s * f, t * g) for s, t in product(signs, repeat=2)]
        + [(-h, s * i, 0) for s in signs]
    )


def dot(p, q):
    return sum(x * y for x, y in zip(p, q))


def angle_iv_deg(ssq):
    """Exact rational enclosure for arccos(sign(ssq)*sqrt(|ssq|)) in degrees
    via 1e-7 degree binary search using exact cos_deg_bounds."""
    pi_lo, pi_hi = pi_bounds()
    lo_tick, hi_tick = 0, 180 * 10**7

    def cmp_cos(deg_f):
        c_lo, c_hi = cos_deg_bounds(deg_f, pi_lo, pi_hi, terms=14)
        sc_lo = signed_sq(c_lo)
        sc_hi = signed_sq(c_hi)
        if sc_lo > ssq:
            return 1   # cos(deg) > true => deg < true_ang
        if sc_hi < ssq:
            return -1  # cos(deg) < true => deg > true_ang
        return 0

    # Find largest lo_tick with cos(lo_tick/1e7) > true
    a, b = 0, 180 * 10**7
    while a < b:
        mid = (a + b + 1) // 2
        if cmp_cos(F(mid, 10**7)) == 1:
            a = mid
        else:
            b = mid - 1
    lo_deg = a / 1e7

    # Find smallest hi_tick with cos(hi_tick/1e7) < true
    a2, b2 = a, 180 * 10**7
    while a2 < b2:
        mid = (a2 + b2) // 2
        if cmp_cos(F(mid, 10**7)) == -1:
            b2 = mid
        else:
            a2 = mid + 1
    hi_deg = a2 / 1e7
    return lo_deg, hi_deg


def check_cos72():
    # (5 - sqrt(5))/2 <= 1.382 <=> 5 - 2.764 <= sqrt(5) <=> 2.236^2 <= 5
    lhs = 5 - 2 * F(1382, 1000)
    assert lhs > 0 and lhs * lhs <= 5
    # Verify 2(1 - cos 72) = (5 - sqrt(5))/2 via exact bound
    pi_lo, pi_hi = pi_bounds()
    c72_lo, c72_hi = cos_deg_bounds(72, pi_lo, pi_hi, terms=14)
    val_hi = 2 * (1 - c72_lo)
    assert val_hi <= F(1382, 1000), float(val_hi)
    return float(val_hi)


def check_examples():
    print("\n=== 2. Nine-point witness and A10-E10 ===")
    # Integer coordinates copied verbatim from lj-nine-directions/files/directions.py (CC BY 4.0)
    nine = [
        (20, -56, 80), (-33, -94, 8), (10, 40, 91),
        (6, 86, -51), (4, 2, -100), (83, 26, -49),
        (-52, 81, 27), (-76, 34, -55), (89, 5, 46),
    ]
    A10 = family(17, 27, 5, 3, 1, 17, 28, 7, 15)
    B10 = family(361, 500, 1633, 1000, 622, 6135, 10000, 9, 20)
    C10 = [
        (3361744, -159447, 2161771), (1125213, 3295587, 1967994),
        (-2784515, 2056743, 2004068), (-2619746, -2054755, 2216961),
        (1053637, -3265352, 2056047), (3275440, 2063854, -1005981),
        (3213101, -2050795, -1212526), (-3882627, -204267, -939936),
        (1333878, 168898, -3767259), (-28323, 205705, 3994607),
    ]
    D10 = [
        (3419327, -153, 2075620), (1185556, 3297505, 1928968),
        (-2559995, 2297159, 2041931), (-2868034, -1843443, 2091912),
        (1032896, -3250392, 2089994), (3172084, -2114477, -1211143),
        (-3794271, 497602, -1164432), (-990959, 3529769, -1599603),
        (1645959, 958617, -3517367), (0, 0, 4000000),
    ]
    E10 = [
        (3358938, -108820, 2169261), (1110493, 3334203, 1910470),
        (-2801684, 2083183, 1952156), (-2630022, -2023945, 2233076),
        (1054817, -3228196, 2113317), (3267687, 2055163, -1048107),
        (3218227, -2062791, -1178097), (-3873374, -228376, -972016),
        (1318940, 103319, -3774881), (-44170, 271101, 3990558),
    ]

    def in_rat_win(z, a=A, b=B, c=C):
        return (signed_sq(a) <= z <= signed_sq(b)) or (-1 <= z <= signed_sq(c))

    def ssq_vals(pts):
        return [F(signed_sq(dot(p, q)), dot(p, p) * dot(q, q)) for p, q in combinations(pts, 2)]

    # Check 9-point
    vals9 = ssq_vals(nine)
    near9 = sum(1 for v in vals9 if v > 0)
    far9 = sum(1 for v in vals9 if v < 0)
    out9 = sum(1 for v in vals9 if not in_rat_win(v))
    assert (near9, far9, out9) == (13, 23, 0)
    n_lo = angle_iv_deg(max(v for v in vals9 if v > 0))
    n_hi = angle_iv_deg(min(v for v in vals9 if v > 0))
    f_lo = angle_iv_deg(max(v for v in vals9 if v < 0))
    print(f"nine: 13 near, 23 far, outside=0; near=[{n_lo[0]:.7f},{n_lo[1]:.7f}]..[{n_hi[0]:.7f},{n_hi[1]:.7f}], min_far=[{f_lo[0]:.7f},{f_lo[1]:.7f}]")

    # Tight negative controls on 9-point window
    eps = F(1, 10 ** 10)
    assert sum(1 for v in vals9 if not in_rat_win(v, A + eps, B, C)) == 0
    assert sum(1 for v in vals9 if not in_rat_win(v, A, B - eps, C)) == 0
    assert sum(1 for v in vals9 if not in_rat_win(v, A, B, C - eps)) == 0
    assert sum(1 for v in vals9 if not in_rat_win(v, A, F(52, 100), C)) > 0  # negative control B=0.52

    expected = {
        "A10": (A10, 21, 24, 20, (57212627, 62920262, 111261266), (F(57), F(63), F(96))),
        "B10": (B10, 21, 24, 11, (60052410, 62975491, 108341431), (F(60), F(63), F(108))),
        "C10": (C10, 19, 26, 13, (57878700, 61999951, 96000048), (F(578787, 10000), F(62), F(96))),
        "D10": (D10, 19, 26, 7, (58000049, 62536197, 96000043), (F(58), F(62536198, 1000000), F(96))),
        "E10": (E10, 19, 26, 1, (58000042, 61999954, 95246665), (F(58), F(62), F(95246665, 1000000))),
    }
    for name, (pts, exp_n, exp_f, exp_out, exp_u, win_deg) in expected.items():
        vals = ssq_vals(pts)
        nn = sum(1 for v in vals if v > 0)
        nf = sum(1 for v in vals if v < 0)
        nout = sum(1 for v in vals if not in_rat_win(v))
        assert (nn, nf, nout) == (exp_n, exp_f, exp_out), (name, nn, nf, nout)
        lo_a = angle_iv_deg(max(v for v in vals if v > 0))
        hi_a = angle_iv_deg(min(v for v in vals if v > 0))
        fa = angle_iv_deg(max(v for v in vals if v < 0))
        # Check strict bracket with cos_deg_bounds directly using 10^-6 deg integer ticks
        pi_lo_k, pi_hi_k = pi_bounds()
        def floor_microdeg(ssq_v):
            # We already bracketed to 1e-7 deg; verify integer microdeg strictly
            u = int(angle_iv_deg(ssq_v)[0] * 1e6)
            assert signed_sq(cos_deg_bounds(F(u, 10**6), pi_lo_k, pi_hi_k, terms=14)[0]) > ssq_v
            assert signed_sq(cos_deg_bounds(F(u + 1, 10**6), pi_lo_k, pi_hi_k, terms=14)[1]) < ssq_v
            return u
        assert floor_microdeg(max(v for v in vals if v > 0)) == exp_u[0]
        assert floor_microdeg(min(v for v in vals if v > 0)) == exp_u[1]
        assert floor_microdeg(max(v for v in vals if v < 0)) == exp_u[2]
        # Window inclusion
        in_w = (lo_a[0] >= float(win_deg[0]) and hi_a[1] <= float(win_deg[1]) and fa[0] >= float(win_deg[2]))
        assert in_w, (name, lo_a, hi_a, fa, win_deg)
        # Fails [58,62] U [96,180]
        in_58 = (lo_a[0] >= 58.0 and hi_a[1] <= 62.0 and fa[0] >= 96.0)
        assert not in_58
        print(f"{name}: {nn}/{nf} out_rat={nout} near=[{lo_a[0]:.7f}..{hi_a[1]:.7f}] min_far={fa[0]:.7f} in_{tuple(float(x) for x in win_deg)}=True in_58_62_96=False")

    # Verify exact extremal rationals for A10
    va = ssq_vals(A10)
    assert max(v for v in va if v > 0) == F(20449, 69733)
    assert min(v for v in va if v > 0) == F(56644, 273333)
    assert max(v for v in va if v < 0) == F(-1225, 9316)
    print("PASS: 9-point & A10-E10 exact arithmetic checks")


def check_section4_lemma():
    print("\n=== 3. Section 4 two-star lemma (exact Fraction) ===")
    a_lo_raw = 1 - 4 * B * B / (1 + A)
    a_hi_raw = 1 - 4 * A * A / (1 + B)
    assert F(235, 1000) < a_lo_raw < a_hi_raw < F(425, 1000)
    s0 = F(847, 1000)
    assert s0 * s0 < 1 - B * B
    pi_lo, pi_hi = pi_bounds()
    cos47_lo, cos47_hi = cos_deg_bounds(47, pi_lo, pi_hi)
    cos43_lo, cos43_hi = cos_deg_bounds(43, pi_lo, pi_hi)
    # sin(47) = cos(43)
    assert cos43_hi < F(732, 1000)
    assert cos47_lo > F(6819, 10000)

    a0, a1 = F(235, 1000), F(425, 1000)
    z0_ub, z1_ub = F(164, 1000), F(547, 1000)
    p0, p1 = F(27, 1000), F(300, 1000)
    q0, q1 = F(958, 1000), F(720, 1000)
    sin47_ub, cos47_lb = F(732, 1000), F(6819, 10000)
    for a, z_ub, p, q in [(a0, z0_ub, p0, q0), (a1, z1_ub, p1, q1)]:
        T = B * (1 + a) / s0
        disc = 1 - a * a - T * T
        assert disc > 0
        # Z(a) = sin47_ub*T - cos47_lb*sqrt(disc) <= z_ub
        # Since sin47_ub*T > z_ub, equivalent to (sin47_ub*T - z_ub)^2 <= cos47_lb^2 * disc
        lhs = sin47_ub * T - z_ub
        assert lhs > 0
        assert lhs * lhs <= cos47_lb * cos47_lb * disc
        assert z_ub * z_ub <= p
        assert 1 - a * a - p - q * q > 0

    slope_Q = (q1 - q0) / (a1 - a0)
    assert slope_Q == F(-119, 95), slope_Q
    # Bracket check: 2*t^2 - 1 + p1 < 0 for t <= a1
    assert 2 * a1 * a1 - 1 + p1 < 0
    # Quadratic coefficient of B*(2t^2-1) - (1-B)*P(t) + 2*s0*t*Q(t)
    quad_coeff = 2 * (B + s0 * slope_Q)
    assert quad_coeff < 0

    def g(t):
        lam = (t - a0) / (a1 - a0)
        P_t = p0 + lam * (p1 - p0)
        Q_t = q0 + lam * (q1 - q0)
        return B * (2 * t * t - 1) - (1 - B) * P_t + 2 * s0 * t * Q_t

    g0, g1 = g(a0), g(a1)
    assert g0 == F(-642383, 6250000), g0
    assert g1 == F(77653, 2000000), g1
    assert g0 > C and g1 > C
    print(f"a in [{float(a_lo_raw):.6f}, {float(a_hi_raw):.6f}] subset (0.235, 0.425)")
    print(f"slope_Q={slope_Q}, quad_coeff={float(quad_coeff):.6f} < 0")
    print(f"endpoints g(0.235)={g0} ({float(g0):.8f}), g(0.425)={g1} ({float(g1):.8f}), both > -0.104")
    print("PASS: Section 4 two-star lemma exact inequalities")


def check_section6_and_7(repo_root: Path):
    print("\n=== 4. Section 6 (36 shells) & Section 7 (chord inequalities) ===")
    assert tuple(2 * (1 - t) for t in (B, A, C)) == (F(47, 50), F(531, 500), F(276, 125))
    delta, a, b, l, u, c, L = map(F, ("0.91", "0.96", "0.99", "0.96", "0.9888", "1.32", "1.472"))
    assert 0 < delta < a < b and delta < l < u < c < L and a * a + delta * delta > b * b
    assert l * l >= F(47, 50) * b * b
    assert u * u <= F(531, 500) * a * a
    assert L * L >= F(276, 125) * b * b
    assert 1 - (delta / (2 * b)) ** 2 <= F(81, 100)
    for r, k in ((delta, F(1)), (c, F(1382, 1000))):
        assert k * (b * b - r * r / 4) + ((b * b - a * a) / r) ** 2 < delta * delta
    c72_hi = check_cos72()
    print(f"Section 7: 47/50, 531/500, 276/125 OK; 2(1-cos72)<={c72_hi:.8f} <= 1.382; all 6 conds OK")

    # Section 6: 36 rows of lj-neighbor-shell/data.json with B10
    data_path = repo_root / "problems/crystals/files/lj-neighbor-shell/data.json"
    rows = json.loads(data_path.read_text(encoding="utf-8"))["shells"]
    assert len(rows) == 36
    B10 = family(361, 500, 1633, 1000, 622, 6135, 10000, 9, 20)
    dots = [F(signed_sq(dot(p, q)), dot(p, p) * dot(q, q)) for p, q in combinations(B10, 2)]
    max_t = max(dots)
    # t*abs(t) < (1/1.0003399)^2 ensures monotonicity in both radii
    r_neg = F(10003399, 10000000)
    r_pos = F(10003398, 10000000)
    assert max_t < signed_sq(1 / r_neg)

    def check_scale(scale):
        bad = []
        for idx, row in enumerate(rows, 1):
            ra, rb, rl, ru, rL = [F(x) for x in row[:5]]
            assert scale * ra < rb
            ok_row = True
            for ssq in dots:
                # dist^2 at common radius R=ra (min) and R=scale*ra (max)
                # dist < r <=> t > 1 - r^2/(2R^2)
                if ssq > 0:
                    if ssq >= signed_sq(1 - rl * rl / (2 * ra * ra)):
                        ok_row = False
                    if ssq <= signed_sq(1 - ru * ru / (2 * (scale * ra) ** 2)):
                        ok_row = False
                else:
                    if ssq >= signed_sq(1 - rL * rL / (2 * ra * ra)):
                        ok_row = False
            if not ok_row:
                bad.append(idx)
        return bad

    bad_pos = check_scale(r_pos)
    bad_neg = check_scale(r_neg)
    assert bad_pos == [], bad_pos
    assert bad_neg == [2, 13, 14], bad_neg
    print(f"Section 6: 36 rows at [a, 1.0003398a] conflicts={bad_pos}; neg ctrl 1.0003399a conflicts={bad_neg}")
    print("PASS: Section 6 & 7")


def parse_edges(line):
    edges = []
    for tok in line.split():
        u, v = map(int, tok.split("-"))
        edges.append((u, v))
    return edges


def is_admissible(n, adj):
    """Check all hereditary local conditions derived from local lemmas."""
    # max deg <= 5
    for v in range(n):
        d = adj[v].bit_count()
        if d > 5:
            return False
        nbrs = [u for u in range(n) if (adj[v] >> u) & 1]
        if d >= 3:
            # No triangle in neighborhood (3 mutually near)
            for i in range(d):
                for j in range(i + 1, d):
                    if (adj[nbrs[i]] >> nbrs[j]) & 1:
                        for k in range(j + 1, d):
                            if ((adj[nbrs[i]] >> nbrs[k]) & 1) and ((adj[nbrs[j]] >> nbrs[k]) & 1):
                                return False
            # Also no triangle at all in entire graph (3 near neighbors of v mutually near = K4)
            # In fact local lemma says: 3 near neighbors of v cannot be mutually near => no K4;
            # Wait: more strictly, near-neighbor gap is (66,90), so 3 neighbors cannot form a triangle
            # (wait: 3 gaps summing to <=270 < 360, so NO K4; AND even a K3 in N(v) implies K4)
        # Induced subgraph on N(v)
        ind_deg = [((adj[u] & adj[v]).bit_count()) for u in nbrs]
        if d == 4:
            # must be P4: sorted degrees [1,1,2,2]
            if sorted(ind_deg) != [1, 1, 2, 2]:
                return False
        elif d == 5:
            # must be C5: all degrees 2 and connected
            if ind_deg != [2, 2, 2, 2, 2]:
                return False
            # check connected (no C3+C2, impossible anyway with deg 2)
    # No independent set of size 5
    if n >= 5:
        for comb in combinations(range(n), 5):
            ok = True
            for i in range(5):
                for j in range(i + 1, 5):
                    if (adj[comb[i]] >> comb[j]) & 1:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                return False
    # No chordless C4
    if n >= 4:
        for a, b, c, d in combinations(range(n), 4):
            # 3 ways to partition {a,b,c,d} into 2 opposite pairs
            for (x, z), (y, w) in [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]:
                if not ((adj[x] >> z) & 1) and not ((adj[y] >> w) & 1):
                    if (
                        ((adj[x] >> y) & 1)
                        and ((adj[y] >> z) & 1)
                        and ((adj[z] >> w) & 1)
                        and ((adj[w] >> x) & 1)
                    ):
                        return False
    return True


def has_two_star(n, adj):
    """Detect Section 4 configuration: adjacent deg-5 p,q sharing r,s with x near r,s,
    y near u,v, and x,y far."""
    deg5 = [v for v in range(n) if adj[v].bit_count() == 5]
    for p in deg5:
        for q in deg5:
            if p >= q or not ((adj[p] >> q) & 1):
                continue
            np = [v for v in range(n) if (adj[p] >> v) & 1 and v != q]
            nq = [v for v in range(n) if (adj[q] >> v) & 1 and v != p]
            common = set(np) & set(nq)
            if len(common) != 2:
                continue
            rs = [v for v in np if v not in common]
            uv = [v for v in nq if v not in common]
            if len(rs) != 2 or len(uv) != 2:
                continue
            r, s = rs
            u, v = uv
            if not ((adj[r] >> s) & 1) or not ((adj[u] >> v) & 1):
                continue
            rest = [w for w in range(n) if w not in ({p, q} | common | {r, s, u, v})]
            for x in rest:
                for y in rest:
                    if x == y:
                        continue
                    if (
                        ((adj[x] >> r) & 1)
                        and ((adj[x] >> s) & 1)
                        and ((adj[y] >> u) & 1)
                        and ((adj[y] >> v) & 1)
                        and not ((adj[x] >> y) & 1)
                    ):
                        return True
    return False


def enumerate_small(max_n=8):
    """Independent enumeration from n=1 to max_n by adding 1 vertex and WL+nx dedup."""
    def canon_key(G):
        return nx.weisfeiler_lehman_graph_hash(G, iterations=4)

    def to_adj(G):
        n = G.number_of_nodes()
        adj = [0] * n
        for u, v in G.edges():
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        return adj

    g0 = nx.Graph()
    g0.add_node(0)
    layer = [g0]
    counts = {}
    for n in range(2, max_n + 1):
        buckets = {}
        for G in layer:
            prev_adj = to_adj(G)
            avail = [v for v in range(n - 1) if prev_adj[v].bit_count() < 5]
            max_d = min(5, len(avail))
            for d in range(max_d + 1):
                for nbrs in combinations(avail, d):
                    adj = prev_adj + [0]
                    for u in nbrs:
                        adj[u] |= 1 << (n - 1)
                        adj[n - 1] |= 1 << u
                    if not is_admissible(n, adj):
                        continue
                    H = G.copy()
                    H.add_node(n - 1)
                    for u in nbrs:
                        H.add_edge(u, n - 1)
                    h = canon_key(H)
                    b = buckets.setdefault(h, [])
                    if not any(nx.is_isomorphic(H, X) for X in b):
                        b.append(H)
        layer = [H for b in buckets.values() for H in b]
        counts[n] = len(layer)
    return counts


def audit_target_graphs_and_logs(repo_root: Path):
    print("\n=== 5. Independent small enumeration (n=2..8) & graphs10/logs audit ===")
    small = enumerate_small(8)
    expected_small = {2: 2, 3: 4, 4: 9, 5: 17, 6: 41, 7: 85, 8: 178}
    print(f"Independent enumeration n=2..8: {[small[k] for k in range(2, 9)]}")
    assert small == expected_small, (small, expected_small)

    tdir = repo_root / "problems/crystals/files/20261226-135129-gavinnull-e861"
    lines10 = [ln.strip() for ln in (tdir / "graphs10.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
    lines216 = [ln.strip() for ln in (tdir / "graphs216.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines10) == 366, len(lines10)
    assert len(lines216) == 216, len(lines216)

    deg_dist = Counter()
    buckets = {}
    ge13 = []
    two_star_rows = []
    for idx, ln in enumerate(lines10):
        edges = parse_edges(ln)
        adj = [0] * 10
        G = nx.Graph()
        G.add_nodes_from(range(10))
        for u, v in edges:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
            G.add_edge(u, v)
        assert is_admissible(10, adj), f"graph {idx} failed admissibility"
        md = max(adj[v].bit_count() for v in range(10))
        deg_dist[md] += 1
        if len(edges) >= 13:
            ge13.append(ln)
        if has_two_star(10, adj):
            two_star_rows.append(idx)
        h = nx.weisfeiler_lehman_graph_hash(G, iterations=4)
        b = buckets.setdefault(h, [])
        assert not any(nx.is_isomorphic(G, X) for X in b), f"duplicate isomorphic graph at {idx}"
        b.append(G)

    assert sorted(deg_dist.items()) == [(2, 6), (3, 231), (4, 107), (5, 22)], deg_dist
    assert ge13 == lines216, "graphs216 mismatch with edge>=13 filter"
    assert two_star_rows == [361], two_star_rows
    print(f"graphs10.txt: 366 admissible, pairwise non-isomorphic; maxdeg={sorted(deg_dist.items())}")
    print(f"graphs216.txt: exact match with E>=13 filter ({len(ge13)}); unique two-star row={two_star_rows}")

    # Verify stn_366.txt completeness
    stn_txt = (tdir / "stn_366.txt").read_text(encoding="utf-8")
    chunk = None
    seen = {}
    for ln in stn_txt.splitlines():
        m = re.match(r"## chunk (\d+):", ln)
        if m:
            chunk = int(m.group(1))
            continue
        m2 = re.match(r"graph (\d+) edges (\d+) (\S+)", ln)
        if m2 and chunk is not None:
            k = int(m2.group(1))
            status = m2.group(3)
            gidx = 15 * k + chunk
            assert gidx not in seen, f"dup {gidx}"
            seen[gidx] = status
    assert set(seen.keys()) == set(range(366)), f"missing: {set(range(366)) - set(seen.keys())}"
    assert all(v == "EXCLUDED" for v in seen.values()), Counter(seen.values())
    print("stn_366.txt: all 366 unique rows (0..365) present and EXCLUDED")

    # Verify caps_216.txt summary
    caps_txt = (tdir / "caps_216.txt").read_text(encoding="utf-8")
    caps_stat = Counter()
    unresolved = []
    chunk = None
    for ln in caps_txt.splitlines():
        m = re.match(r"## chunk (\d+):", ln)
        if m:
            chunk = int(m.group(1))
            continue
        m2 = re.match(r"graph (\d+) edges (\d+) (\S+)", ln)
        if m2 and chunk is not None:
            k = int(m2.group(1))
            st = m2.group(3)
            caps_stat[st] += 1
            if st != "EXCLUDED":
                unresolved.append((12 * k + chunk, st, ln))
    print(f"caps_216.txt status counts: {dict(caps_stat)}; unresolved={len(unresolved)}")
    for u in unresolved:
        print("  ", u[2], f"(chunk_idx={u[0]})")
    print("PASS: enumeration, graph audit, and solver log checks")


def main():
    repo_root = Path(sys.argv[1])
    check_local_lemmas()
    check_examples()
    check_section4_lemma()
    check_section6_and_7(repo_root)
    audit_target_graphs_and_logs(repo_root)
    print("\nALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
