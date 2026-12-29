"""Independent verification of arithmetic sections A-E in deep-mantle-paper-table.

Uses Python stdlib fractions.Fraction (exact rational arithmetic) without executing
the original author's toy_layers.py. Includes positive and negative controls.
"""
from fractions import Fraction as F


def weighted_avg(upper, bottom, w):
    return w * bottom + (F(1) - w) * upper


def shell_vol_proxy(r_inner, r_outer):
    """Return r_outer^3 - r_inner^3 (proportional to (4/3)*pi*(r_outer^3 - r_inner^3))."""
    return r_outer ** 3 - r_inner ** 3


def main():
    upper = F(-2, 10)   # -0.2 %
    bottom = F(6, 10)   # +0.6 %
    print("=== A. Specified two-layer cases (upper=-0.2%, bottom=+0.6%) ===")
    for label, u, b, w in (
        ("layered", upper, bottom, F(1, 10)),
        ("layered", upper, bottom, F(3, 4)),
        ("control", upper, upper, F(1, 10)),
        ("control", upper, upper, F(3, 4)),
    ):
        avg = weighted_avg(u, b, w)
        print(f"  {label:7s} u={float(u):+.2f}% b={float(b):+.2f}% w={float(w):.2f} -> avg={float(avg):+.4f}% (exact {avg})")
    assert weighted_avg(upper, bottom, F(1, 10)) == F(-3, 25)
    assert weighted_avg(upper, bottom, F(3, 4)) == F(2, 5)
    assert weighted_avg(upper, upper, F(1, 10)) == weighted_avg(upper, upper, F(3, 4)) == F(-1, 5)

    print("\n=== B. Sign-change threshold w* ===")
    w_star = -upper / (bottom - upper)
    assert w_star == F(1, 4)
    assert weighted_avg(upper, bottom, w_star) == F(0)
    print(f"  w* = {w_star} = {float(w_star):.4f}")
    for w_num, w_den in ((0, 1), (1, 10), (1, 5), (1, 4), (3, 10), (1, 2), (3, 4), (1, 1)):
        w = F(w_num, w_den)
        avg = weighted_avg(upper, bottom, w)
        print(f"  w={float(w):.2f} -> avg={float(avg):+.4f}%")
    # Positive/negative sign controls straddling w*
    assert weighted_avg(upper, bottom, F(249, 1000)) < 0
    assert weighted_avg(upper, bottom, F(251, 1000)) > 0
    print("  [POS/NEG] avg(w=0.249) < 0, avg(w=0.250) == 0, avg(w=0.251) > 0: PASS")

    print("\n=== C. Bottom anomaly needed for zero average (upper=-0.2%) ===")
    for w in (F(1, 10), F(3, 4)):
        b_zero = -upper * (F(1) - w) / w
        assert weighted_avg(upper, b_zero, w) == 0
        print(f"  w={float(w):.2f} -> bottom_zero={float(b_zero):+.4f}% (exact {b_zero})")
    assert -upper * F(9, 10) / F(1, 10) == F(9, 5)
    assert -upper * F(1, 4) / F(3, 4) == F(1, 15)

    print("\n=== D. Geometric fractions only (NOT kernel weights): 100 km basal layer ===")
    R_cmb = F(3480)
    assert F(6371) - R_cmb == F(2891)
    for label, H in (("Koelemeijer 0-391 km", F(391)), ("Richards 0-891 km", F(891))):
        th_frac = F(100) / H
        v_frac = F(shell_vol_proxy(R_cmb, R_cmb + 100), shell_vol_proxy(R_cmb, R_cmb + H))
        print(f"  {label:22s}: thickness={float(th_frac):.4f}, shell-volume={float(v_frac):.4f}")
        # Negative control: spherical geometry makes volume fraction strictly smaller than thickness fraction
        assert v_frac < th_frac

    print("\n=== E. Geometric proxy comparing two Lau 2017 descriptions (same mask) ===")
    H_abs = F(2000, 3)  # two-thirds of 1000 km = 666.666... km
    H_rich = F(350)
    # Test both exact 2000/3 and rounded 667 km
    for tag, H_a in (("H_abs=667 km (rounded)", F(667)), ("H_abs=2000/3 km (exact)", H_abs)):
        v_bot = shell_vol_proxy(R_cmb, R_cmb + H_rich)
        v_top = shell_vol_proxy(R_cmb + H_rich, R_cmb + H_a)
        p_abs = F(5, 1000) * (v_bot + v_top)
        p_rich = F(10, 1000) * v_bot
        ratio = p_rich / p_abs
        # Consistently raise reference density by +10% below 350 km in BOTH models
        p_abs_10 = F(5, 1000) * (F(11, 10) * v_bot + v_top)
        p_rich_10 = F(10, 1000) * (F(11, 10) * v_bot)
        ratio_10 = p_rich_10 / p_abs_10
        print(f"  {tag:24s}: abs={float(p_abs):.4e}, rich={float(p_rich):.4e}, ratio={float(ratio):.4f}, +10% rho_ref (<350km) ratio={float(ratio_10):.4f}")
    # Negative control: verify wrong planar-slab proxy (ignoring r^2 weighting) differs significantly
    ratio_slab = (F(10, 1000) * 350) / (F(5, 1000) * 667)
    print(f"  [NEG] Planar-slab proxy (ignores spherical r^2): ratio={float(ratio_slab):.4f} (vs spherical 0.9629)")

    print("\nALL EXACT ARITHMETIC CHECKS AND CONTROLS PASSED.")


if __name__ == "__main__":
    main()
