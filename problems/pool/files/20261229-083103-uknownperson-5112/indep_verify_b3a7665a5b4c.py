#!/usr/bin/env python3
"""Independent verification for pool/legacy-b3a7665a5b4c (Boyle 1662 tables).

Uses exact Fraction arithmetic for all products, deviations, consistency filters,
error bounds, and bubble/temperature probes, plus NumPy SVD / polyfit for log-log
OLS slopes (independent of the manual sum formula).
"""

from fractions import Fraction
import math
import numpy as np

# Condensation table (p. 60): (A, B, D) in quarter-inch divisions / inches Hg; C = 29 1/8 = 233/8
C_COMP = Fraction(233, 8)
COMP = [
    (48, Fraction(0), Fraction(466, 16)),
    (46, Fraction(23, 16), Fraction(489, 16)),
    (44, Fraction(45, 16), Fraction(511, 16)),
    (42, Fraction(70, 16), Fraction(536, 16)),
    (40, Fraction(99, 16), Fraction(565, 16)),
    (38, Fraction(126, 16), Fraction(37)),
    (36, Fraction(162, 16), Fraction(628, 16)),
    (34, Fraction(200, 16), Fraction(666, 16)),
    (32, Fraction(241, 16), Fraction(707, 16)),
    (30, Fraction(287, 16), Fraction(753, 16)),
    (28, Fraction(338, 16), Fraction(805, 16)),
    (26, Fraction(403, 16), Fraction(869, 16)),
    (24, Fraction(475, 16), Fraction(941, 16)),
    (23, Fraction(515, 16), Fraction(981, 16)),
    (22, Fraction(559, 16), Fraction(1025, 16)),
    (21, Fraction(607, 16), Fraction(1073, 16)),
    (20, Fraction(665, 16), Fraction(1131, 16)),
    (19, Fraction(45), Fraction(1186, 16)),
    (18, Fraction(780, 16), Fraction(1246, 16)),
    (17, Fraction(859, 16), Fraction(1324, 16)),
    (16, Fraction(930, 16), Fraction(1406, 16)),
    (15, Fraction(1023, 16), Fraction(1490, 16)),
    (14, Fraction(1141, 16), Fraction(1607, 16)),
    (13, Fraction(1259, 16), Fraction(1724, 16)),
    (12, Fraction(1415, 16), Fraction(1881, 16)),
]

# Rarefaction table (p. 64): (A, B, D) in inches; C = 29 3/4 = 119/4
C_RAR = Fraction(119, 4)
RAR = [
    (Fraction(1), Fraction(0), C_RAR),
    (Fraction(3, 2), Fraction(85, 8), Fraction(153, 8)),
    (Fraction(2), Fraction(123, 8), Fraction(115, 8)),
    (Fraction(3), Fraction(162, 8), Fraction(76, 8)),
    (Fraction(4), Fraction(181, 8), Fraction(57, 8)),
    (Fraction(5), Fraction(193, 8), Fraction(45, 8)),
    (Fraction(6), Fraction(199, 8), Fraction(39, 8)),
    (Fraction(7), Fraction(204, 8), Fraction(34, 8)),
    (Fraction(8), Fraction(208, 8), Fraction(30, 8)),
    (Fraction(9), Fraction(211, 8), Fraction(25, 8)),
    (Fraction(10), Fraction(214, 8), Fraction(3)),
    (Fraction(12), Fraction(217, 8), Fraction(21, 8)),
    (Fraction(14), Fraction(220, 8), Fraction(18, 8)),
    (Fraction(16), Fraction(222, 8), Fraction(2)),
    (Fraction(18), Fraction(223, 8), Fraction(15, 8)),
    (Fraction(20), None, Fraction(14, 8)),
    (Fraction(24), Fraction(226, 8), Fraction(12, 8)),
    (Fraction(28), Fraction(227, 8), Fraction(11, 8)),
    (Fraction(32), Fraction(228, 8), Fraction(10, 8)),
]


def ols_slope_np(xs, ys) -> float:
    lx = np.log(np.array([float(x) for x in xs], dtype=np.float64))
    ly = np.log(np.array([float(y) for y in ys], dtype=np.float64))
    # Independent SVD-based least squares with intercept
    design = np.column_stack([lx, np.ones_like(lx)])
    coef, _, _, _ = np.linalg.lstsq(design, ly, rcond=None)
    return float(coef[0])


def stats_ad(rows):
    vals = np.array([float(a * d) for a, _, d in rows], dtype=np.float64)
    mean = float(np.mean(vals))
    cv_pct = float(np.std(vals, ddof=0) / mean * 100.0)
    k0 = rows[0][0] * rows[0][2]
    devs = [(float(a), float((a * d / k0 - 1) * 100)) for a, _, d in rows]
    mn = min(devs, key=lambda t: t[1])
    mx = max(devs, key=lambda t: t[1])
    sl = ols_slope_np([r[0] for r in rows], [r[2] for r in rows])
    return mean, cv_pct, mn, mx, sl


def main() -> None:
    print("[A] Condensation table (25 rows) and 20-row consistency-filtered subset")
    k0 = 48 * C_COMP
    assert k0 == Fraction(1398)
    m25, cv25, mn25, mx25, sl25 = stats_ad(COMP)
    print(f"  all 25: 48*C={k0}, mean={m25:.6f}, pop_CV={cv25:.6f}%, min={mn25}, max={mx25}, slope={sl25:.6f}")

    bad_comp = [(a, d - (b + C_COMP)) for a, b, d in COMP if d != b + C_COMP]
    print(f"  D-(B+C)!=0 ({len(bad_comp)} rows): {[(a, str(diff), float(diff)) for a, diff in bad_comp]}")
    c20 = [(a, b, d) for a, b, d in COMP if d == b + C_COMP]
    assert len(c20) == 20
    m20, cv20, mn20, mx20, sl20 = stats_ad(c20)
    print(f"  filtered 20: mean={m20:.6f}, pop_CV={cv20:.6f}%, min={mn20}, max={mx20}, slope={sl20:.6f}")

    # Ratios and gauge negative control
    d_map = {a: d for a, _, d in COMP}
    print(f"  ratios: D[24]/D[48]={float(d_map[24]/d_map[48]):.6f}, D[12]/D[48]={float(d_map[12]/d_map[48]):.6f}")
    ab_nz = [float(a * b) for a, b, _ in COMP if b > 0]
    print(f"  neg_control_gauge_only: A=48 -> 0; nonzero A*B min={min(ab_nz)}, max={max(ab_nz)}")

    # D vs E*
    gt = [a for a, _, d in COMP[1:] if d > k0 / a]
    le = [a for a, _, d in COMP[1:] if d <= k0 / a]
    diffs_16 = [(a, float((d - k0 / a) * 16)) for a, _, d in COMP[1:]]
    other_16 = [v for a, v in diffs_16 if a not in (12, 15)]
    print(f"  D>E* rows (excl row 0): {len(gt)}, <=: {le}; A=12 diff={dict(diffs_16)[12]:.2f}/16, A=15 diff={dict(diffs_16)[15]:.2f}/16, other 22 in [{min(other_16):.2f}, {max(other_16):.2f}]/16")
    print(f"  dash checks: A=38 B+C={COMP[5][1]+C_COMP}, A=19 D-C={COMP[17][2]-C_COMP}")
    print(f"  E* exact (42,40,28,20): {[f'{float(k0/a):.4f}' for a in (42,40,28,20)]}, 42={k0/42}")

    print("\n[B] Rarefaction table (19 rows), filtered 18/17 subsets, and residual bounds")
    bad_rar = [(float(a), None if b is None else str(d - (C_RAR - b))) for a, b, d in RAR if b is None or d != C_RAR - b]
    print(f"  C-B!=D or missing B: {bad_rar}")
    r18 = [(a, b, d) for a, b, d in RAR if b is None or d == C_RAR - b]
    r17 = [(a, b, d) for a, b, d in RAR if b is not None and d == C_RAR - b]
    assert (len(RAR), len(r18), len(r17)) == (19, 18, 17)
    for lbl, rows in [("rar19", RAR), ("rar18", r18), ("rar17", r17)]:
        sl = ols_slope_np([r[0] for r in rows], [r[2] for r in rows])
        print(f"  {lbl}: n={len(rows)}, log-log slope={sl:.6f}")

    print("  residuals in 1/8 inch divisions and relative %:")
    for a, b, d in RAR[1:]:
        e = C_RAR / a
        rel = float((a * d / C_RAR - 1) * 100)
        div8 = float((d - e) * 8)
        print(f"    A={float(a):>4.1f}: D={float(d):.4f}, E*={float(e):.4f}, D-E*={div8:+.2f} (1/8 in), rel={rel:+.2f}%")

    # Half-division counterexamples and conditional A=32 bound
    half = Fraction(1, 16)
    a15_shift = C_RAR / Fraction(153, 8) - Fraction(3, 2)
    assert a15_shift == Fraction(1, 18) and a15_shift < half
    a0 = Fraction(19, 20)
    low_req = [C_RAR * a0 / d for a, _, d in RAR if 1 < a <= 5]
    low_ok = all(abs(req - a) < half for req, (a, _, _) in zip(low_req, [r for r in RAR if 1 < r[0] <= 5]))
    assert low_ok
    a_last, b_last, d_last = RAR[-1]
    assert a_last == 32 and d_last == C_RAR - b_last
    rhs_max = (C_RAR + half) * (1 + half) / (a_last - half)
    gap = (d_last - 2 * half) - rhs_max
    assert gap == Fraction(1089, 8176)
    print(f"  A=1.5 shift at exact C,D,A0: {a15_shift} ({float(a15_shift):.6f} in) < 1/16 ({float(half):.6f})")
    print(f"  A0=0.95 required A for 1.5..5: {[f'{float(x):.4f}' for x in low_req]} (all within ±1/16: {low_ok})")
    print(f"  A=32 bound: D_min={float(d_last-2*half):.6f}, (C*A0/A)_max={float(rhs_max):.6f}, gap={gap} ({float(gap):.6f} in)")

    print("\n[C] Bubble accession & 3 K thermal probes")
    bubble_d = C_RAR * Fraction(17, 16) / 2
    print(f"  A=2 +1/16 in air: D_pred={float(bubble_d):.7f} vs E*={float(C_RAR/2):.4f} vs table={float(Fraction(115,8)):.4f}")
    assert C_RAR / 3 == Fraction(119, 12) and C_RAR / 3 - 9 == Fraction(11, 12)
    tfac = (288.15 + 3.0) / 288.15
    print(f"  3 K at 288.15 K: factor={tfac:.6f} (+{(tfac-1)*100:.4f}%), A=12 D: {float(d_map[12]):.4f} -> {float(d_map[12])*tfac:.6f}")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
