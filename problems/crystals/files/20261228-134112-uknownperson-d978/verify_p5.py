"""Independent rigorous proof (pure Python integer/Fraction + mpmath.iv) for crystals record 20261226-155830-gavinnull-d4ed.

Proves using exact rational/integer arithmetic and mpmath.iv cross-checks:
1. For the exact rational 5-atom periodic arrangement in p5_chhhh.json (at scale 1),
   the Lennard-Jones energy per atom (V(r) = r^-12 - 2 r^-6, each pair counted once)
   satisfies E(p5_chhhh) <= E_p5_up.
2. Independently proves a rigorous lower bound E_FCC >= E_fcc_lo using exact lattice
   sums over Z^3_even and a Voronoi cell tail bound (volume 2, covering radius 1).
3. Verifies E_p5_up < E_fcc_lo strictly (so FCC is not optimal in P_5).
4. Controls:
   - Positive/consistency control: rigorous FCC upper bound bracket satisfies E_fcc_lo <= E_fcc_up.
   - Negative control: simple cubic (SC) lattice upper bound and scaled p5_chhhh (1.2x)
     are strictly above E_fcc_lo (do NOT falsely fall below FCC).

Does not import or execute any author script or problems/crystals/tools/crystal.py.
"""

from fractions import Fraction
import json
import math
import sys
import time
import mpmath
from mpmath import iv

mpmath.mp.dps = 50
iv.dps = 50


def round_up_dec(q: Fraction, digits: int = 12) -> str:
    scale = 10 ** digits
    n = -((-q.numerator * scale) // q.denominator)
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // scale}.{n % scale:0{digits}d}"


def round_down_dec(q: Fraction, digits: int = 12) -> str:
    scale = 10 ** digits
    n = (q.numerator * scale) // q.denominator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // scale}.{n % scale:0{digits}d}"


def exact_p5_upper(json_path: str, R: int = 45, scale_factor: Fraction = Fraction(1, 1)):
    """Rigorous upper bound on E(p5_chhhh) per atom at given scale_factor.
    Uses V(r) = r^-12 - 2 r^-6 = d^-6 - 2 d^-3 (d = r^2). For all r > 1, V(r) < 0,
    so omitting pairs with r > R (R >= 2) only increases the energy.
    """
    t0 = time.time()
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    cell = [[Fraction(x) * scale_factor for x in row] for row in data["cell"]]
    atoms = [[Fraction(x) for x in row] for row in data["atoms"]]
    n = len(atoms)
    assert n == 5

    c00, c10, c11, c20, c21, c22 = (
        cell[0][0], cell[1][0], cell[1][1], cell[2][0], cell[2][1], cell[2][2]
    )
    assert cell[0][1] == 0 and cell[0][2] == 0 and cell[1][2] == 0
    assert c00 > 0 and c11 > 0 and c22 > 0
    assert R >= 2
    vol = c00 * c11 * c22

    lcm_cell = 1
    for row in cell:
        for q in row:
            lcm_cell = math.lcm(lcm_cell, q.denominator)
    lcm_atom = 1
    for row in atoms:
        for q in row:
            lcm_atom = math.lcm(lcm_atom, q.denominator)
    D = lcm_cell * lcm_atom
    D2 = D * D
    R2_int = R * R * D2
    RD = R * D

    C00 = int(c00 * lcm_cell)
    C10 = int(c10 * lcm_cell)
    C11 = int(c11 * lcm_cell)
    C20 = int(c20 * lcm_cell)
    C21 = int(c21 * lcm_cell)
    C22 = int(c22 * lcm_cell)
    AF = [[int(x * lcm_atom) for x in row] for row in atoms]

    # Check fractional coordinates lie in [0, 1), so |df_k| < lcm_atom
    for row in AF:
        for v in row:
            assert 0 <= v < lcm_atom

    S = 1 << 64
    D6 = D2 * D2 * D2
    D12 = D6 * D6
    SD12 = S * D12
    TwoSD6 = 2 * S * D6

    def sum_shifted(df1: int, df2: int, df3: int, half_space: bool = False):
        assert abs(df1) < lcm_atom and abs(df2) < lcm_atom and abs(df3) < lcm_atom
        n3_max = int(math.ceil(R / float(c22))) + 2
        assert (n3_max * lcm_atom - lcm_atom) * C22 > RD
        n3_min = 0 if half_space else -n3_max
        acc = 0
        cnt = 0
        min_d_int = None
        for n3 in range(n3_min, n3_max + 1):
            u3 = n3 * lcm_atom + df3
            z_int = u3 * C22
            if z_int > RD or z_int < -RD:
                continue
            rem_y = math.isqrt(R2_int - z_int * z_int)
            y_base = u3 * C21
            u2_lo = (-rem_y - y_base) // C11 - 1
            u2_hi = (rem_y - y_base) // C11 + 1
            n2_lo = (u2_lo - df2) // lcm_atom - 1
            n2_hi = (u2_hi - df2) // lcm_atom + 1
            if half_space and n3 == 0:
                n2_lo = max(n2_lo, 0)
            for n2 in range(n2_lo, n2_hi + 1):
                u2 = n2 * lcm_atom + df2
                y_int = u2 * C11 + y_base
                yz2 = y_int * y_int + z_int * z_int
                if yz2 > R2_int:
                    continue
                rem_x = math.isqrt(R2_int - yz2)
                x_base = u2 * C10 + u3 * C20
                u1_lo = (-rem_x - x_base) // C00 - 1
                u1_hi = (rem_x - x_base) // C00 + 1
                n1_lo = (u1_lo - df1) // lcm_atom - 1
                n1_hi = (u1_hi - df1) // lcm_atom + 1
                if half_space and n3 == 0 and n2 == 0:
                    n1_lo = max(n1_lo, 1)
                for n1 in range(n1_lo, n1_hi + 1):
                    u1 = n1 * lcm_atom + df1
                    x_int = u1 * C00 + x_base
                    d_int = x_int * x_int + yz2
                    if d_int <= R2_int:
                        if d_int == 0:
                            raise ValueError("Coincident atoms")
                        if min_d_int is None or d_int < min_d_int:
                            min_d_int = d_int
                        d3 = d_int * d_int * d_int
                        d6 = d3 * d3
                        acc += (SD12 + d6 - 1) // d6 - TwoSD6 // d3
                        cnt += 1
        return acc, cnt, min_d_int

    s_self, c_self, md_self = sum_shifted(0, 0, 0, half_space=True)
    s_pair = 0
    c_pair = 0
    md_all = md_self
    for i in range(n):
        for j in range(i + 1, n):
            sp, cp, mdp = sum_shifted(
                AF[j][0] - AF[i][0], AF[j][1] - AF[i][1], AF[j][2] - AF[i][2], half_space=False
            )
            s_pair += sp
            c_pair += cp
            if mdp is not None and (md_all is None or mdp < md_all):
                md_all = mdp

    E_upper = Fraction(s_self * n + s_pair, n * S)
    min_r = math.sqrt(md_all / D2)
    dt = time.time() - t0
    return E_upper, float(vol), c_self, c_pair, min_r, dt


def exact_fcc_bounds(R: int = 60):
    """Independent rigorous lower and upper bounds on E_FCC using exact integer sums
    on L = {(a,b,c) in Z^3 : a+b+c even} (Voronoi volume 2, covering radius 1).
    Proof of covering radius <= 1: round x to nearest integer m (|delta_i| <= 1/2).
    If sum m is even, |x-m|^2 <= 3/4 <= 1. If odd, flip coordinate k with largest delta_k:
    |x-m'|^2 <= (1-delta_k)^2 + 2*delta_k^2 = 1 - 2*delta_k + 3*delta_k^2 <= 1 for delta_k in [0, 1/2].
    """
    t0 = time.time()
    assert R >= 3
    R2 = R * R
    S = 1 << 70
    a6_up = a6_lo = a12_up = a12_lo = 0
    pts = 0
    for c in range(1, R + 1):
        c2 = c * c
        b_max = min(c, math.isqrt(R2 - c2))
        for b in range(0, b_max + 1):
            bc2 = b * b + c2
            a_max = min(b, math.isqrt(R2 - bc2))
            for a in range(0, a_max + 1):
                if (a + b + c) & 1:
                    continue
                d = a * a + bc2
                nz = (a != 0) + (b != 0) + (c != 0)
                perms = 1 if (a == b == c) else (3 if (a == b or b == c) else 6)
                mult = perms * (1 << nz)
                d3 = d * d * d
                d6 = d3 * d3
                a6_up += mult * ((S + d3 - 1) // d3)
                a6_lo += mult * (S // d3)
                a12_up += mult * ((S + d6 - 1) // d6)
                a12_lo += mult * (S // d6)
                pts += mult

    rm2 = R - 2
    pi_up = Fraction(355, 113)
    tail6_up = 2 * pi_up * (
        Fraction(1, 3 * rm2 ** 3) + Fraction(1, 2 * rm2 ** 4) + Fraction(1, 5 * rm2 ** 5)
    )
    tail12_up = 2 * pi_up * (
        Fraction(1, 9 * rm2 ** 9) + Fraction(1, 5 * rm2 ** 10) + Fraction(1, 11 * rm2 ** 11)
    )
    A6_up = Fraction(a6_up, S) + tail6_up
    A6_lo = Fraction(a6_lo, S)
    A12_up = Fraction(a12_up, S) + tail12_up
    A12_lo = Fraction(a12_lo, S)

    # Lower bound valid for ALL scales t > 0 by completing the square
    E_fcc_lo = -(A6_up * A6_up) / (2 * A12_lo)

    # Upper bound at explicit rational scale t = 68677 / 100000 (nn distance ~ 0.97124)
    # Note: omitted |v|>R points have r = t*|v| > 0.68677*60 > 41 > 1 => V(r) < 0.
    t = Fraction(68677, 100000)
    t6 = (t * t) ** 3
    t12 = t6 * t6
    E_fcc_up = Fraction(1, 2) * (A12_up / t12 - 2 * A6_lo / t6)

    # Note: exact nearest-neighbor-1 sums
    A6_nn1_up = A6_up * 8
    A12_nn1_lo = A12_lo * 64
    dt = time.time() - t0
    return E_fcc_lo, E_fcc_up, pts, A6_nn1_up, A12_nn1_lo, tail6_up, dt


def exact_sc_upper_control(R: int = 12):
    """Negative control: simple cubic (SC) lattice upper bound at nn distance 1 (V(r)<0 for r>R)."""
    R2 = R * R
    S = 1 << 64
    s_up = 0
    pts = 0
    for c in range(1, R + 1):
        c2 = c * c
        b_max = min(c, math.isqrt(R2 - c2))
        for b in range(0, b_max + 1):
            bc2 = b * b + c2
            a_max = min(b, math.isqrt(R2 - bc2))
            for a in range(0, a_max + 1):
                d = a * a + bc2
                nz = (a != 0) + (b != 0) + (c != 0)
                perms = 1 if (a == b == c) else (3 if (a == b or b == c) else 6)
                mult = perms * (1 << nz)
                d3 = d * d * d
                d6 = d3 * d3
                s_up += mult * ((S + d6 - 1) // d6 - 2 * (S // d3))
                pts += mult
    return Fraction(s_up, 2 * S), pts


def main():
    json_path = sys.argv[1]
    R_p5 = int(sys.argv[2]) if len(sys.argv) > 2 else 45
    R_fcc = int(sys.argv[3]) if len(sys.argv) > 3 else 60

    E_p5_up, vol, cs, cp, min_r, dt_p5 = exact_p5_upper(json_path, R=R_p5)
    print(f"p5_chhhh (R={R_p5}): E <= {round_up_dec(E_p5_up, 12)} (rigorous upper bound)")
    print(f"  unit cell volume = {vol:.10f}, min pair distance = {min_r:.10f}")
    print(f"  included pairs: {cs} self (half-space) + {cp} cross, elapsed = {dt_p5:.2f}s")

    E_fcc_lo, E_fcc_up, pts, A6_nn1_up, A12_nn1_lo, tail6, dt_fcc = exact_fcc_bounds(R=R_fcc)
    print(f"FCC (R={R_fcc}): E_FCC >= {round_down_dec(E_fcc_lo, 12)} (rigorous lower bound)")
    print(f"FCC control (t=68677/100000, R={R_fcc}): E_FCC <= {round_up_dec(E_fcc_up, 12)} (rigorous upper bound)")
    print(f"  points = {pts}, A6_nn1 <= {round_up_dec(A6_nn1_up, 9)}, A12_nn1 >= {round_down_dec(A12_nn1_lo, 9)}, tail6 <= {float(tail6):.3e}, elapsed = {dt_fcc:.2f}s")

    # Negative controls
    E_sc_up, sc_pts = exact_sc_upper_control(R=12)
    E_p5_scaled_up, _, _, _, _, _ = exact_p5_upper(json_path, R=20, scale_factor=Fraction(6, 5))
    print(f"Negative control SC (nn=1, R=12): E_SC <= {round_up_dec(E_sc_up, 12)} (pts={sc_pts})")
    print(f"Negative control p5_chhhh scaled 1.2x (R=20): E <= {round_up_dec(E_p5_scaled_up, 12)}")

    # Final certified checks with mpmath.iv
    iv_p5 = iv.mpf([E_p5_up.numerator, E_p5_up.numerator]) / iv.mpf([E_p5_up.denominator, E_p5_up.denominator])
    iv_fcc_lo = iv.mpf([E_fcc_lo.numerator, E_fcc_lo.numerator]) / iv.mpf([E_fcc_lo.denominator, E_fcc_lo.denominator])
    iv_fcc_up = iv.mpf([E_fcc_up.numerator, E_fcc_up.numerator]) / iv.mpf([E_fcc_up.denominator, E_fcc_up.denominator])
    gap = E_fcc_lo - E_p5_up
    iv_gap = iv_fcc_lo - iv_p5

    print(f"Check FCC bracket valid (E_fcc_lo <= E_fcc_up): {E_fcc_lo <= E_fcc_up} (width <= {round_up_dec(E_fcc_up - E_fcc_lo, 12)})")
    print(f"Check SC > FCC_lo (negative control): {E_sc_up > E_fcc_lo}")
    print(f"Check p5*1.2 > FCC_lo (negative control): {E_p5_scaled_up > E_fcc_lo}")
    print(f"THEOREM CHECK (E_p5_up < E_fcc_lo): {E_p5_up < E_fcc_lo}")
    print(f"Certified gap (E_fcc_lo - E_p5_up) >= {round_down_dec(gap, 12)}")
    print(f"mpmath.iv FCC bracket width: {mpmath.nstr(iv_fcc_up.b - iv_fcc_lo.a, 10)}")
    print(f"mpmath.iv certified gap: {iv_gap}")
    assert E_fcc_lo <= E_fcc_up
    assert E_sc_up > E_fcc_lo
    assert E_p5_scaled_up > E_fcc_lo
    assert E_p5_up < E_fcc_lo
    assert iv_gap.a > 0


if __name__ == "__main__":
    main()
