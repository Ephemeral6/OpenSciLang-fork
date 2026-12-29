"""Independent exact-rational verification script for legacy-7ede1a428765
(Ohm 1841 English translation p. 416 single-segment relation & integerization error bounds).

Uses only Python standard library (fractions.Fraction, math.floor) with zero local paths.
"""

from fractions import Fraction
from math import floor


HALF = Fraction(1, 2)


def round_half_up_nonneg(x: Fraction) -> int:
    if x < 0:
        raise ValueError("Input must be nonnegative")
    return floor(x + HALF)


def cell_abs_sup(i: int, r: int) -> Fraction:
    lo = max(i - HALF, Fraction(0)) * max(r - HALF, Fraction(0))
    hi = (i + HALF) * (r + HALF)
    return max(hi - i * r, i * r - lo)


def cell_rel_sup(i: int, r: int) -> Fraction:
    if i == 0 or r == 0:
        return Fraction(1)
    lo = (i - HALF) * (r - HALF)
    hi = (i + HALF) * (r + HALF)
    return max((i * r - lo) / lo, (hi - i * r) / hi)


def rel_formula(i: int, r: int) -> Fraction:
    return Fraction(1, 2 * i - 1) + Fraction(1, 2 * r - 1) + Fraction(1, (2 * i - 1) * (2 * r - 1))


def count_rel_le(rmax: int, pct_num: int, pct_den: int = 100) -> int:
    # Condition: (4*i*r)/((2*i-1)*(2*r-1)) <= 1 + pct_num/pct_den
    # Exact integer inequality: 4*i*r*pct_den <= (pct_den + pct_num)*(2*i-1)*(2*r-1)
    total = 0
    rhs_mul = pct_den + pct_num
    for i in range(1, 256):
        a = 2 * i - 1
        def ok(r: int) -> bool:
            return 4 * i * r * pct_den <= rhs_mul * a * (2 * r - 1)
        if not ok(rmax):
            continue
        lo, hi = 1, rmax
        while lo < hi:
            mid = (lo + hi) // 2
            if ok(mid):
                hi = mid
            else:
                lo = mid + 1
        total += rmax - lo + 1
    return total


def main() -> None:
    print("=== 1. Integer division irreversibility (A in 0..255, L in 1..255) ===")
    total_pairs = 256 * 255
    floor_exact = 0
    floor_worst = (-1, 0, 0, 0)
    rnd_exact = 0
    rnd_worst = (-1, 0, 0, 0)
    for A in range(256):
        for L in range(1, 256):
            qf = A // L
            loss_f = A - qf * L
            if loss_f == 0:
                floor_exact += 1
            if loss_f > floor_worst[0]:
                floor_worst = (loss_f, A, L, qf)
            qr = (2 * A + L) // (2 * L)
            err_r = abs(A - qr * L)
            if err_r == 0:
                rnd_exact += 1
            if err_r > rnd_worst[0]:
                rnd_worst = (err_r, A, L, qr)
    print(f"  total_pairs={total_pairs}")
    print(f"  floor: exact={floor_exact}, max_loss={floor_worst[0]} at (A={floor_worst[1]}, L={floor_worst[2]}, q={floor_worst[3]})")
    print(f"  round: exact={rnd_exact}, max_abs={rnd_worst[0]} at (A={rnd_worst[1]}, L={rnd_worst[2]}, q={rnd_worst[3]})")

    print("\n=== 2. Absolute rounding error bounds (half-up, u8 x u16) ===")
    for i, r in [(1, 1), (0, 255), (255, 510), (255, 65535)]:
        s = cell_abs_sup(i, r)
        print(f"  abs_sup({i},{r}) = {s} = {float(s):.4f} V")
    # Bounded input I <= 255, R <= 65535
    inner_hi = (254 + HALF) * (65534 + HALF) - 254 * 65534
    top_edge_i = (255 - HALF) * 65535
    top_lo = 255 * 65535 - (255 - HALF) * (65535 - HALF)
    edge_i = Fraction(65535, 2)
    print(f"  bounded_inputs: inner_hi_sup={inner_hi} ({float(inner_hi):.2f}), top_edge_max={edge_i} ({float(edge_i):.2f}), corner_lo={top_lo} ({float(top_lo):.2f} V at I=254.5, R=65534.5)")
    # Supremum unattainability check
    for k in (10, 100, 10000):
        x = 255 + HALF - Fraction(1, k)
        y = 65535 + HALF - Fraction(1, k)
        d = x * y - 255 * 65535
        assert d < cell_abs_sup(255, 65535)
    print("  unattainability verified for eps in {1e-1, 1e-2, 1e-4}")

    print("\n=== 3. Relative error closed form & comparison ===")
    mism = sum(
        1 for i in range(1, 60) for r in range(1, 600)
        if cell_rel_sup(i, r) != rel_formula(i, r)
    )
    print(f"  pairs checked (1<=i<60, 1<=r<600): {59*599}, mismatches={mism}")
    print(f"  (1,1) at I=R=0.5: rel_err = {cell_rel_sup(1, 1)} ({float(cell_rel_sup(1, 1))*100:.0f}%)")
    for r in (65535, 510):
        print(f"  r={r}:")
        for i in (1, 2, 10, 50, 100, 255):
            sup = float(cell_rel_sup(i, r))
            approx_corr = float(Fraction(1, 2 * i - 1) + Fraction(1, 2 * r - 1))
            approx_old = float(Fraction(1, 2 * i) + Fraction(1, 2 * r))
            print(f"    i={i:3d}: sup={sup:.6f} ({sup*100:7.3f}%) | corr={approx_corr:.6f} | old={approx_old:.6f}")

    N = 255 * 65535
    print(f"\n=== 4. Relative error threshold counts (N={N}) ===")
    for pct in (1, 5, 10):
        c = count_rel_le(65535, pct, 100)
        print(f"  <= {pct:2d}%: {c} / {N} ({c/N*100:.2f}%)")
    c510 = count_rel_le(510, 1, 100)
    print(f"  r<=510, <=1%: {c510} / {255*510} ({c510/(255*510)*100:.2f}%)")

    print("\n=== 5. OpenStax Ex. 9.8, split rounding, battery & u16xu16 ===")
    i_a = round_half_up_nonneg(Fraction(3, 1000))
    I_hot_mA = Fraction(9, 2940) * 1000
    i_hot = round_half_up_nonneg(I_hot_mA)
    print(f"  Ex 9.8a: 3 mA -> u8 A={i_a}, V={i_a*3000}; u16 mA=3 -> mV={3*3000}")
    print(f"  Ex 9.8b: 9V/2940ohm = {float(I_hot_mA):.6f} mA -> round={i_hot} mA -> {i_hot*2940} mV (err={(9000-i_hot*2940)/9000*100:.1f}%)")
    R1 = R2 = Fraction(14, 10)
    print(f"  split_round (R1=R2=1.4, I=10): sep={10*(round_half_up_nonneg(R1)+round_half_up_nonneg(R2))} V, sum={10*round_half_up_nonneg(R1+R2)} V, true={10*(R1+R2)} V")
    grid = [Fraction(k, 20) for k in range(201)]
    diffs = [abs(round_half_up_nonneg(a) + round_half_up_nonneg(b) - round_half_up_nonneg(a + b)) for a in grid for b in grid]
    print(f"  grid [0,10] step 0.05: total={len(diffs)}, diff={sum(1 for d in diffs if d)}, max_ohm={max(diffs)}")
    print(f"  battery (12V, 1ohm, 2A): terminal={12-2*1} V, voltage(2,1)={2*1} V, load={12//2 - 1} ohm")
    prod = 65535 * 65535
    u32max = 2**32 - 1
    print(f"  u16xu16={prod}, u32max={u32max}, fits={prod <= u32max}, bits={prod.bit_length()}, max_mA_as_A={65535/1000}")


if __name__ == "__main__":
    main()
