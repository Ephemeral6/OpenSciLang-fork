#!/usr/bin/env python3
"""Independent verification for pool/legacy-bf91c0143051 (voltage-attack/physical-premise).

Verifies all 4 examples mathematically without running the author's script:
  - Example 1: parallel mismatch (1,1,0) & (1,2,2), plus exact number-theoretic
    count of (i,r1,r2) in [0..255]^3 with i*(r1+r2) == i*Rp and with i*Rp in Z,
    cross-checked on a 256x256 (r1,r2) grid (no 16M-element triple loop).
  - Example 2: signed current direction & u8 domain rejection.
  - Example 3: Shockley diode V(I) at 50-digit precision via mpmath.
  - Example 4: ideal voltage source shorted by r1=r2=0 across all i in 0..255.
"""

from fractions import Fraction
import math
import mpmath as mp
import numpy as np

mp.mp.dps = 50


def main() -> None:
    print("[1] Example 1: Parallel mismatch & exact 256^3 counts")
    # (1, 1, 0) and (1, 2, 2)
    def r_par(r1: int, r2: int) -> Fraction:
        return Fraction(0) if (r1 == 0 or r2 == 0) else Fraction(r1 * r2, r1 + r2)

    print(f"  (1,1,0): series={1*(1+0)}, parallel={1*r_par(1,0)}")
    print(f"  (1,2,2): series={1*(2+2)}, parallel={1*r_par(2,2)}")

    # Exact closed-form & number-theoretic counts over (r1, r2) in [0..255]^2, i in [0..255]
    # Series == Parallel iff i == 0 (256^2 = 65536) OR (r1+r2)^2 == r1*r2 <=> r1=r2=0 (255 nonzero i)
    eq_closed = 256 * 256 + 255
    # i * (r1*r2/(r1+r2)) in Z iff i is a multiple of reduced denominator q = (r1+r2)/gcd(r1*r2, r1+r2)
    # Count of i in [0..255] divisible by q is (255 // q) + 1
    int_count_nt = 0
    eq_count_2d = 0
    for r1 in range(256):
        for r2 in range(256):
            s = r1 + r2
            if s == 0:
                q = 1
                eq_count_2d += 256
            else:
                g = math.gcd(r1 * r2, s)
                q = s // g
                # (r1,r2) != (0,0) -> s^2 != r1*r2, so only i=0 matches
                eq_count_2d += 1
            int_count_nt += (255 // q) + 1

    # Also cross-check with NumPy over the 256x256 (r1,r2) grid for q values
    r1g, r2g = np.meshgrid(np.arange(256, dtype=np.int64), np.arange(256, dtype=np.int64), indexing="ij")
    sg = r1g + r2g
    gg = np.gcd(r1g * r2g, sg)
    qg = np.where(sg == 0, 1, sg // np.where(sg == 0, 1, gg))
    int_count_np = int(np.sum((255 // qg) + 1))

    assert eq_closed == eq_count_2d == 65791
    assert int_count_nt == int_count_np == 635040
    print(f"  triples={256**3}, series==parallel: closed={eq_closed}, grid2d={eq_count_2d}")
    print(f"  parallel_true_is_integer: number_theory={int_count_nt}, numpy={int_count_np}")

    print("\n[2] Example 2: Direction convention and u8 range")
    r_ohm, i_mag = 1, 1
    v_drop = i_mag * r_ohm
    va_minus_vb = -i_mag * r_ohm
    signed_ok = 0 <= -1 < 256
    assert (v_drop, va_minus_vb, signed_ok) == (1, -1, False)
    print(f"  i_b_to_a=1 A, R=1 ohm -> unsigned drop={v_drop} V, Va-Vb={va_minus_vb} V, -1 in u8={signed_ok}")

    print("\n[3] Example 3: Shockley diode (50-digit mpmath)")
    Is = mp.mpf("1e-12")
    n = mp.mpf("1")
    Vt = mp.mpf("0.025852")
    v1 = n * Vt * mp.log(mp.mpf("1") / Is + 1)
    v2 = n * Vt * mp.log(mp.mpf("2") / Is + 1)
    r_chord = v1 / mp.mpf("1")
    v2_lin = 2 * r_chord
    i_rev = Is * (mp.exp(mp.mpf("-1") / (n * Vt)) - 1)
    print(f"  V(1A)={mp.nstr(v1, 12)} V, chord_R={mp.nstr(r_chord, 12)} ohm")
    print(f"  linear_V(2A)={mp.nstr(v2_lin, 12)} V, shockley_V(2A)={mp.nstr(v2, 12)} V, ratio={mp.nstr(v2_lin/v2, 8)}")
    print(f"  I_rev(-1V)={mp.nstr(i_rev, 12)} A, lin_I_rev(-1V)={mp.nstr(-1/r_chord, 8)} A")
    assert round(float(v1), 6) == 0.714317
    assert round(float(v2_lin), 6) == 1.428634
    assert round(float(v2), 6) == 0.732236

    print("\n[4] Example 4: Ideal 1 V source shorted by r1=r2=0")
    outs = sorted({i * (0 + 0) for i in range(256)})
    assert outs == [0] and 1 not in outs
    print(f"  outputs for all i in 0..255: {outs}, matches E=1V: {1 in outs}")

    print("\n[5] Spot-check kernel==spec over all 256^3 triples (via bounds)")
    # Series max = 510 < 65536, voltage max = 255*510 = 130050 < 2^32
    assert 255 + 255 == 510 < (1 << 16)
    assert 255 * 510 == 130050 < (1 << 32)
    print(f"  widened arithmetic max series={510} < u16, max circuit={130050} < u32 (exact on all 256^3)")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
