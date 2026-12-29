"""Independent exact-rational and NACA-0021 verification for Condruz et al. (2020).

Source: Condruz et al., Mater. Plast. 57(2), 45-56 (2020),
        doi:10.37358/MP.20.2.5350.
Comparison: Jin & Mann, J. Phys.: Conf. Ser. 3224, 062055 (2026),
        doi:10.1088/1742-6596/3224/6/062055.
Target record: legacy-96c790ebebd3.
Uses Python standard library only (fractions, math).
"""

from fractions import Fraction
import math


def naca_perimeter(thickness, chord, closed_te, n_steps=50000):
    a4 = -0.1036 if closed_te else -0.1015

    def yt(x):
        return 5.0 * thickness * (
            0.2969 * math.sqrt(x)
            - 0.1260 * x
            - 0.3516 * x * x
            + 0.2843 * x ** 3
            + a4 * x ** 4
        )

    arc = 0.0
    xp, yp = 0.0, 0.0
    for i in range(1, n_steps + 1):
        beta = math.pi * i / n_steps
        x = 0.5 * (1.0 - math.cos(beta))
        y = yt(x)
        arc += math.hypot(x - xp, y - yp)
        xp, yp = x, y
    te_gap = 2.0 * yt(1.0)
    return chord * 2.0 * arc, chord * te_gap


def radius_cmp(n_blades, chord_um, sigma_milli, r_um):
    if not (1 <= n_blades <= 12 and 1 <= chord_um <= 10 ** 6 and 1 <= sigma_milli <= 3000 and 1 <= r_um <= 10 ** 7):
        return None
    lhs = n_blades * chord_um * 1000
    rhs = sigma_milli * r_um
    return 0 if lhs < rhs else (1 if lhs == rhs else 2)


def tunnel_ok(v_dm_s, rpm, has_window=False, has_power=False):
    return (104 <= v_dm_s <= 152) and (rpm >= 1) and (not has_window) and (not has_power)


def main():
    print("=== 1. Table 1 solidity & radius algebra (exact Fraction) ===")
    n_blades = 3
    c1, c2 = Fraction(7, 100), Fraction(45, 1000)
    s1, s2 = Fraction(1, 2), Fraction(35, 100)
    print(f"sigma1/sigma2 = {s1/s2} = {float(s1/s2):.12f}")
    print(f"c1/c2         = {c1/c2} = {float(c1/c2):.12f}")
    print(f"same radius exact? {s1/s2 == c1/c2}")
    for label, k in [("sigma=Nc/R", 1), ("sigma=Nc/D", 2)]:
        r1 = n_blades * c1 / s1 / k
        r2 = n_blades * c2 / s2 / k
        print(f"{label}: R1={r1} m ({float(r1):.6f}), R2={r2} m ({float(r2):.6f}), R2/R1={float(r2/r1):.6f}")

    # Rounding compatibility check (maintainer example R = 7/18 m and interval)
    r_common = Fraction(7, 18)
    s1_c = n_blades * c1 / r_common
    s2_c = n_blades * c2 / r_common
    print(f"Rounding check R=7/18 m ({float(r_common):.6f}): sigma1={s1_c}={float(s1_c):.5f}, sigma2={s2_c}={float(s2_c):.5f}")
    # Exact common-radius interval assuming sigma1 in [0.45, 0.55) and sigma2 in [0.345, 0.355)
    r_lo = max(n_blades * c1 / Fraction(55, 100), n_blades * c2 / Fraction(355, 1000))
    r_hi = min(n_blades * c1 / Fraction(45, 100), n_blades * c2 / Fraction(345, 1000))
    print(f"Common R interval for [0.45,0.55) & [0.345,0.355): [{float(r_lo):.6f}, {float(r_hi):.6f}] m (nonempty={r_lo < r_hi})")
    assert r_lo < r_hi

    print("\n=== 2. NACA 0021 perimeter (p. 49: 94 mm + 6 mm overlap) ===")
    # Positive control: zero thickness -> perimeter = 2 * chord
    p_zero, te_zero = naca_perimeter(0.0, 45.0, True, n_steps=10000)
    print(f"Positive control (t=0, c=45 mm): perimeter={p_zero:.6f} mm (exact 90.0), te_gap={te_zero:.6f}")
    assert abs(p_zero - 90.0) < 1e-9

    for closed in (False, True):
        for ch in (45.0, 70.0):
            p_val, te_val = naca_perimeter(0.21, ch, closed, n_steps=50000)
            tag = "closed_TE" if closed else "open_TE  "
            print(f"{tag} c={ch:4.1f} mm: surface={p_val:.3f} mm, te_gap={te_val:.3f} mm, sum={p_val+te_val:.3f} mm")
    p45, _ = naca_perimeter(0.21, 45.0, True, n_steps=50000)
    print(f"ratio 94/perimeter(45, closed) = {94.0/p45:.4f}; diff = {(p45-94.0)/94.0*100:.2f}%")
    print(f"scaled 94*70/45 = {94.0*70.0/45.0:.3f} mm; +6 mm overlap = {94.0*70.0/45.0 + 6.0:.3f} mm")

    print("\n=== 3. Figure 14 visual points (approx +/-0.2 m/s, +/-8 rpm) & TSR ===")
    pts1 = [(10.4, 117), (12.35, 240), (14.1, 265), (15.2, 282)]
    pts2 = [(10.4, 42), (12.35, 135), (14.1, 192), (15.2, 228)]
    for label, pts, ch, sig in [("type1", pts1, c1, s1), ("type2", pts2, c2, s2)]:
        mono = all(pts[i][1] < pts[i + 1][1] for i in range(len(pts) - 1))
        print(f"{label} monotone={mono}")
        for v, rpm in pts:
            omega = rpm * 2.0 * math.pi / 60.0
            r_est = float(n_blades * ch / sig)
            print(f"  v={v:5.2f} m/s, rpm={rpm:3d}: lambda(Nc/sigma)={omega*r_est/v:.3f}, lambda(Nc/2sigma)={omega*0.5*r_est/v:.3f}")
    assert all(a[1] > b[1] for a, b in zip(pts1, pts2))
    print("type1 > type2 at all 4 points: True")

    print("\n=== 4. Unit bridge (Jin & Mann 2026, p. 6) ===")
    for hz in (Fraction(28, 100), Fraction(44, 100)):
        print(f"{float(hz):.2f} Hz = {float(hz*60):.1f} rpm")

    print("\n=== 5. Contract boundary checks ===")
    for label, args in [
        ("type1 exact", (3, 70000, 500, 420000)),
        ("type2 385714 um", (3, 45000, 350, 385714)),
        ("type2 385715 um", (3, 45000, 350, 385715)),
        ("neg sigma=0", (3, 70000, 0, 420000)),
        ("neg n=0", (0, 70000, 500, 420000)),
    ]:
        print(f"radius_cmp {label:16s} {args} -> {radius_cmp(*args)}")
    for label, args in [
        ("ok 12.0 m/s", (120, 200, False, False)),
        ("edge 10.4 m/s", (104, 1, False, False)),
        ("edge 15.2 m/s", (152, 1, False, False)),
        ("neg 10.3 m/s", (103, 1, False, False)),
        ("neg 15.3 m/s", (153, 1, False, False)),
        ("neg 17.0 m/s", (170, 200, False, False)),
        ("neg window", (120, 200, True, False)),
        ("neg power", (120, 200, False, True)),
        ("neg rpm=0", (120, 0, False, False)),
    ]:
        print(f"tunnel_ok  {label:14s} {args} -> {tunnel_ok(*args)}")

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
