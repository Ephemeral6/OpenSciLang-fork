#!/usr/bin/env python3
"""Independent chunked verification for pool/legacy-39a561253512 (Ohm §20 divider order).

Low-memory design: loops over A in 0..255 processing 256x256=65,536 pairs per slice (< 5 MB RAM).
"""

from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
import numpy as np


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def main() -> None:
    print("[1] Positive & small failure witnesses")
    # Positive: A=12, lam=4, Lam=2, L=6
    pos = ((12 // 6) * 4, 12 // 6, (12 * 4) // 6, 12 - (12 // 6) * 2, (12 // 6) * 2)
    check(pos == (8, 2, 8, 8, 4), f"positive failed: {pos}")
    print(f"  pos (A=12, lam=4, Lam=2): P1={pos[0]}, S={pos[1]}, P2={pos[2]}, P3={pos[3]}, rest={pos[4]} (PASS)")
    # Failure: A=10, lam=2, Lam=1, L=3
    neg = (F(20, 3), 10 // 3, (10 // 3) * 2, (10 * 2) // 3, 10 - (10 // 3) * 1, (10 // 3) * 1)
    check(neg == (F(20, 3), 3, 6, 6, 7, 3), f"neg failed: {neg}")
    print(f"  neg (A=10, lam=2, Lam=1): exact={neg[0]}, S={neg[1]}, P1={neg[2]}, P2={neg[3]}, P3={neg[4]}, rest={neg[5]} (PASS)")

    print("\n[2] Chunked exhaustive scan over A, lam, Lam in 0..255 with L = lam + Lam > 0")
    lam_g, Lam_g = np.meshgrid(np.arange(256, dtype=np.int64), np.arange(256, dtype=np.int64), indexing="ij")
    mask = (lam_g + Lam_g) > 0
    lam = lam_g[mask]
    Lam = Lam_g[mask]
    L = lam + Lam
    n_slice = lam.size  # 65535

    total = 0
    p1_ne_p2 = 0
    s0_p2ge1 = 0
    p3_ne_p1 = 0
    p3_ties = 0
    p3_max = -1
    p3_eq_mod = True
    k2_viol = 0
    k2_min, k2_max = 10**9, -10**9
    k1_viol = 0
    k1_max = -10**9
    max_e1_val, max_e1_frac, max_e1_arg = -1.0, F(0), None
    max_e2_val, max_e2_frac, max_e2_arg = -1.0, F(0), None

    for a in range(256):
        total += n_slice
        S = a // L
        p1 = S * lam
        p2 = (a * lam) // L
        p3 = a - S * Lam
        p1_ne_p2 += int(np.sum(p1 != p2))
        s0_p2ge1 += int(np.sum((S == 0) & (p2 >= 1)))
        d = p3 - p1
        p3_ne_p1 += int(np.sum(d != 0))
        if not bool(np.all(d == (a % L))):
            p3_eq_mod = False
        dm = int(d.max())
        if dm > p3_max:
            p3_max = dm
            p3_ties = int(np.sum(d == dm))
        elif dm == p3_max:
            p3_ties += int(np.sum(d == dm))

        k2 = a - p2 - (a * Lam) // L
        k2_viol += int(np.sum(k2 != 0))
        k2_min = min(k2_min, int(k2.min()))
        k2_max = max(k2_max, int(k2.max()))

        k1 = a - p1 - S * Lam
        k1_viol += int(np.sum(k1 != 0))
        k1_max = max(k1_max, int(k1.max()))

        e1 = a * lam - p1 * L
        r1 = e1 / L
        i1 = int(np.argmax(r1))
        if r1[i1] > max_e1_val:
            max_e1_val = float(r1[i1])
            max_e1_frac = F(int(e1[i1]), int(L[i1]))
            max_e1_arg = (a, int(lam[i1]), int(Lam[i1]))

        e2 = a * lam - p2 * L
        r2 = e2 / L
        i2 = int(np.argmax(r2))
        if r2[i2] > max_e2_val:
            max_e2_val = float(r2[i2])
            max_e2_frac = F(int(e2[i2]), int(L[i2]))
            max_e2_arg = (a, int(lam[i2]), int(Lam[i2]))

    check(total == 16776960 and p1_ne_p2 == 16153000 and s0_p2ge1 == 13616228, "P1/P2 counts mismatch")
    check(max_e1_frac == F(65025, 256) and max_e1_arg == (255, 255, 1), "max_e1 mismatch")
    check(max_e2_frac == F(508, 509) and max_e2_arg == (2, 254, 255), "max_e2 mismatch")
    check(p3_ne_p1 == 16656402 and p3_max == 255 and p3_ties == 32640 and p3_eq_mod, "P3 mismatch")
    check(k2_viol == 16330414 and k2_min == 0 and k2_max == 1, "KVL P2 mismatch")
    check(k1_viol == 16656402 and k1_max == 255, "KVL P1 mismatch")
    print(f"  triples={total}, p1!=p2={p1_ne_p2} ({p1_ne_p2/total*100:.2f}%), S0&p2>=1={s0_p2ge1}")
    print(f"  maxerr P1={max_e1_frac} ({float(max_e1_frac):.8f} V) at {max_e1_arg}")
    print(f"  maxerr P2={max_e2_frac} ({float(max_e2_frac):.8f} V) at {max_e2_arg}")
    print(f"  p3!=p1={p3_ne_p1} ({p3_ne_p1/total*100:.2f}%), max={p3_max} V, ties={p3_ties}, all(P3-P1==A%L)={p3_eq_mod}")
    print(f"  KVL P2 viol={k2_viol} ({k2_viol/total*100:.2f}%), range=[{k2_min}, {k2_max}] V | KVL P1 viol={k1_viol}, max={k1_max} V")

    print("\n[3] OpenStax Example 9.6 tungsten filament")
    R0, alpha, dT = F(35, 100), F(45, 10000), F(2830)
    Rh = R0 * (1 + alpha * dT)
    ratio = Rh / R0
    I_hot = F(12) / Rh
    v_cold = I_hot * R0
    share = R0 / Rh
    check(Rh == F(19229, 4000) and ratio == F(13735, 1000), "Rh check failed")
    print(f"  Rh={Rh} ({float(Rh):.5f} Ohm), Rh/R0={float(ratio):.3f}x, I(12V)={float(I_hot):.5f} A, coldpred={float(v_cold):.5f} V ({float(share)*100:.2f}%, under={float(1-share)*100:.2f}%)")
    print(f"  int kernel: round(I)={round(float(I_hot))}, round(Rh)={round(float(Rh))}, product={round(float(I_hot))*round(float(Rh))} V (rel={(round(float(I_hot))*round(float(Rh))-12)/12*100:+.2f}%)")

    print("\n[4] Rounding modes & 1% error-rate grid (i in 1..255, r in 1..510)")
    hu = lambda x: int(Decimal(str(x)).quantize(Decimal(1), rounding=ROUND_HALF_UP))
    print(f"  (2.5, 4.5): exact=11.25, banker={round(2.5)*round(4.5)}, halfup={hu(2.5)*hu(4.5)}, floor={int(2.5)*int(4.5)}")
    i = np.arange(1, 256, dtype=np.int64)[:, None]
    r = np.arange(1, 511, dtype=np.int64)[None, :]
    num_fl = ((i + 1) * (r + 1) - i * r) * 100
    den_fl = (i + 1) * (r + 1)
    fl_le = int(np.sum(num_fl <= den_fl))
    fl_lt = int(np.sum(num_fl < den_fl))
    hi, lo = (2 * i + 1) * (2 * r + 1), (2 * i - 1) * (2 * r - 1)
    hu_le = int(np.sum(((hi - 4 * i * r) * 100 <= hi) & ((4 * i * r - lo) * 100 <= lo)))
    check(fl_le == 35967 and fl_lt == 35950 and hu_le == 82635 and i.size * r.size == 130050, "rounding grid mismatch")
    print(f"  total={i.size*r.size}, floor <=1%={fl_le} ({fl_le/(i.size*r.size)*100:.2f}%), floor <1%={fl_lt}, halfup <=1%={hu_le} ({hu_le/(i.size*r.size)*100:.2f}%)")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
