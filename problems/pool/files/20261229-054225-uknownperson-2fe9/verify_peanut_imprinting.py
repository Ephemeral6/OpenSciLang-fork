#!/usr/bin/env python3
"""Independent pure-stdlib statistical verifier for legacy-778067b9a264.

Recomputes all exact two-sided Fisher tests (sum of hypergeometric tables with
P <= P_obs), exact odds ratios, exact symmetric two-sided binomial tests,
inclusion-exclusion overlap, YH plastid-flip sensitivity, screening funnel,
and A. ipaensis assembly size gap using Python's fractions.Fraction and math.

Zero third-party dependencies. Byte-identical LF output under `-I -B` and `-I -B -O`.
"""

from fractions import Fraction
import math
import sys


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def fisher_exact_2s(a, b, c, d):
    require(min(a, b, c, d) >= 0 and (a + b + c + d) > 0, "invalid 2x2 table")
    r1, r2, c1 = a + b, c + d, a + c
    denom = math.comb(r1 + r2, c1)

    def prob(x):
        return Fraction(math.comb(r1, x) * math.comb(r2, c1 - x), denom)

    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return sum((prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs), Fraction(0))


def odds_ratio(a, b, c, d):
    require(min(a, b, c, d) >= 0 and b * c > 0, "zero OR denominator")
    return Fraction(a * d, b * c)


def binom_exact_2s(k, n):
    require(0 <= k <= n and n >= 0, "invalid binomial args")
    m = min(k, n - k)
    tail = sum(math.comb(n, i) for i in range(m + 1))
    return Fraction(min(2 * tail, 1 << n), 1 << n)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(newline="\n")

    # 0. Closed-form controls
    require(fisher_exact_2s(2, 0, 0, 2) == Fraction(1, 3), "ctrl F(2,0,0,2)")
    require(fisher_exact_2s(3, 0, 0, 3) == Fraction(1, 10), "ctrl F(3,0,0,3)")
    require(fisher_exact_2s(50, 50, 50, 50) == Fraction(1, 1), "ctrl balanced")
    require(binom_exact_2s(0, 4) == Fraction(1, 8), "ctrl B(0,4)")
    require(binom_exact_2s(2, 4) == Fraction(1, 1), "ctrl B(2,4)")
    print("[0] Closed-form Fisher & binomial controls PASSED")

    # 1. Section 1: Diploid A. ipaensis & BC1 shift & assembly gap
    or_ipa = odds_ratio(88, 134 - 88, 9, 896 - 9)
    p_ipa = float(fisher_exact_2s(88, 134 - 88, 9, 896 - 9))
    require(or_ipa == Fraction(39028, 207), "A. ipaensis OR")
    require(1.12e-81 < p_ipa < 1.14e-81, "A. ipaensis p")
    asm_gap = 1485213272 - 1353504219
    require(asm_gap == 131709053, "assembly gap")
    print(f"[1] A. ipaensis: 88/134 ({88/134*100:.2f}%) vs 9/896 ({9/896*100:.2f}%), OR={or_ipa}={float(or_ipa):.2f}, p={p_ipa:.3e}")
    print(f"    BC1 diffs: hm=95-6={95-6}pp, ctrl=100-91={100-91}pp, net={89-9}pp; A.ipaensis Y4-Araip1.1={asm_gap} bp")

    # 2. Section 2: Unidirectional IpaDur2 hybrid & tetraploid recovery
    or_hyb = odds_ratio(64, 98 - 64, 295, 15480 - 295)
    p_hyb = float(fisher_exact_2s(64, 98 - 64, 295, 15480 - 295))
    p_hyb_dir = binom_exact_2s(64, 65)
    p_ctrl_dir = float(binom_exact_2s(295, 295 + 317))
    p_ov = binom_exact_2s(49, 49)
    require(or_hyb == Fraction(97184, 1003), "hybrid OR")
    require(6.10e-82 < p_hyb < 6.12e-82, "hybrid p")
    require(p_hyb_dir == Fraction(33, 1 << 63), "hybrid dir p")
    require(0.395 < p_ctrl_dir < 0.397, "ctrl dir p")
    require(p_ov == Fraction(1, 1 << 48), "override 49v0 p")
    print(f"[2] IpaDur2: 64/98 ({64/98*100:.2f}%), 1/98, 33/98 mid; ctrl 295 vs 317 /15480 p={p_ctrl_dir:.4f}")
    print(f"    OR={or_hyb}={float(or_hyb):.2f}, Fisher p={p_hyb:.3e}, dir p={float(p_hyb_dir):.3e}, Tet1=63/64 ({63/64*100:.4f}%), 49v0 p={float(p_ov):.2e}")

    # 3. Section 3: Cultivated peanut apparent outcrosses & YH-flip
    overlap_4a = 13 + 10 - 21
    gap = 8 - overlap_4a
    p_pool = binom_exact_2s(20, 21)
    p_tif = binom_exact_2s(13, 13)
    p_yh = binom_exact_2s(7, 8)
    p_flip = binom_exact_2s(14, 21)
    or_out = odds_ratio(20, 3, 3, 82)
    p_out = float(fisher_exact_2s(20, 3, 3, 82))
    p_swap = float(fisher_exact_2s(8, 0, 3, 15))
    iid_ctrl = 18 * (Fraction(3, 85) ** 2)
    require(overlap_4a == 2 and gap == 6, "overlap gap")
    require(p_pool == Fraction(11, 524288) and p_tif == Fraction(1, 4096) and p_yh == Fraction(9, 128), "outcross binom")
    require(p_flip == Fraction(24805, 131072) and Fraction(14, 7) == 2, "YH flip")
    require(or_out == Fraction(1640, 9) and iid_ctrl == Fraction(162, 7225), "outcross OR/iid")
    print(f"[3] Outcrosses: funnel=4349->35 ({35/4349*100:.2f}%)->4 ({4/4349*100:.3f}%); Fig4a overlap={overlap_4a} vs Fig4b=8 (gap={gap})")
    print(f"    pooled 20v1: p={p_pool}={float(p_pool):.4e}; Tif 13v0: p={p_tif}={float(p_tif):.4e}; YH 7v1: p={p_yh}={float(p_yh):.7f}")
    print(f"    YH-flipped 14v7: ratio=2.0x (<5x), p={p_flip}={float(p_flip):.4f}; Fig4b 8/8->0/8")
    print(f"    pooled vs ctrl: OR={or_out}={float(or_out):.2f}, p={p_out:.4e}; Fig4b 8/8 vs 3/18 ({3/18*100:.2f}%): p={p_swap:.4e}; iid={iid_ctrl}={float(iid_ctrl):.5f}")

    # 4. Section 4: Stylosanthes
    or_sa = odds_ratio(17, 327 - 17, 2, 650 - 2)
    p_sa = float(fisher_exact_2s(17, 327 - 17, 2, 650 - 2))
    or_sa_cl = odds_ratio(11, 321 - 11, 2, 650 - 2)
    p_sa_cl = float(fisher_exact_2s(11, 321 - 11, 2, 650 - 2))
    or_sg = odds_ratio(11, 283 - 11, 1, 179 - 1)
    p_sg = float(fisher_exact_2s(11, 283 - 11, 1, 179 - 1))
    require(or_sa == Fraction(2754, 155) and or_sa_cl == Fraction(1782, 155) and or_sg == Fraction(979, 136), "Stylo ORs")
    require(5.15e-7 < p_sa < 5.18e-7 and 1.77e-4 < p_sa_cl < 1.78e-4 and 0.0337 < p_sg < 0.0339, "Stylo p")
    print(f"[4] S.ang: 17/327 vs 2/650 OR={or_sa}={float(or_sa):.2f} p={p_sa:.3e}; excl 6: 11/321 OR={or_sa_cl}={float(or_sa_cl):.2f} p={p_sa_cl:.3e}")
    print(f"    S.gui: 11/283 vs 1/179 OR={or_sg}={float(or_sg):.2f} p={p_sg:.4f}; shared=7 sites (peanut=181 pairs, distinct units); phasing 0/4 vs 6/6")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
