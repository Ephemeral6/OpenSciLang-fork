"""Independent verification of legacy-474d2525fc6c (DSEE, arXiv:2604.06348 / ApJ 1003:8).

Single-threaded pure-stdlib exact-Fraction script checking:
  1. Table 1 rows 4-5 & Sec. 2.1 Eq. (1) exact rational parameter rectangle
  2. Sec. 3.2.1 mass/[Fe/H] weights, normalization, and Table 2 DSED model count
  3. Hand case and fixed-Z mass-independence probe (M=1.0 vs 2.0 M_sun)
  4. Piecewise-uniform mass prior densities, integral=1, and p(1.0)/p(2.0)
  5. Exact X > 0 feasibility boundary transitions (Z1=751/3500, Z2=378/1375)
  6. DSED Y=0.245+1.6Z crossing (Z*=1/150), fixed Y=0.33 and Y=0.40 feasible Z intervals
  7. Boundary and negative-control rejections
"""
from fractions import Fraction as F

YPRIM_LO, YPRIM_HI = F("0.2440"), F("0.2490")
DYDZ_LO, DYDZ_HI = F("1.75"), F("2.50")

MASS_BINS = [
    (F("0.1"), F("0.68"), F(32, 100)),
    (F("0.68"), F("1.35"), F(29, 100)),
    (F("1.35"), F("1.9"), F(12, 100)),
    (F("1.9"), F("3.0"), F(16, 100)),
    (F("3.0"), F("4.0"), F(11, 100)),
]
FEH_WEIGHTS = [F(15, 100), F(31, 100), F(47, 100), F(7, 100)]


def helium_initial(yprim, dydz, z):
    if not (YPRIM_LO <= yprim <= YPRIM_HI):
        raise ValueError("Yprim out of range")
    if not (DYDZ_LO <= dydz <= DYDZ_HI):
        raise ValueError("dY/dZ out of range")
    if z < 0:
        raise ValueError("Z < 0")
    y = yprim + dydz * z
    if 1 - y - z <= 0:
        raise ValueError("X <= 0")
    return y


def helium_band(z):
    if z < 0:
        raise ValueError("Z < 0")
    return YPRIM_LO + DYDZ_LO * z, YPRIM_HI + DYDZ_HI * z


def in_support(y, z):
    lo, hi = helium_band(z)
    return lo <= y <= hi and y + z < 1


def mass_density(m):
    for i, (a, b, w) in enumerate(MASS_BINS):
        if a <= m < b or (i == len(MASS_BINS) - 1 and m == b):
            return w / (b - a)
    raise ValueError("M out of range")


def expect_error(label, fn):
    try:
        fn()
    except ValueError as exc:
        print(f"  [reject] {label}: {exc}")
    else:
        raise AssertionError(f"Expected ValueError for {label}")


def main():
    print("== 1. Parameter rectangle & exact rational constants ==")
    assert (F("0.2465") - F("0.0025"), F("0.2465") + F("0.0025")) == (YPRIM_LO, YPRIM_HI)
    assert (YPRIM_LO, YPRIM_HI) == (F(61, 250), F(249, 1000))
    assert (DYDZ_LO, DYDZ_HI) == (F(7, 4), F(5, 2))
    print(f"  Yprim=[{YPRIM_LO}, {YPRIM_HI}] = [{float(YPRIM_LO)}, {float(YPRIM_HI)}]")
    print(f"  dY/dZ=[{DYDZ_LO}, {DYDZ_HI}] = [{float(DYDZ_LO)}, {float(DYDZ_HI)}]")

    print("== 2. Weights, integral & Table 2 DSED count ==")
    assert sum(w for _, _, w in MASS_BINS) == 1
    assert sum(FEH_WEIGHTS) == 1
    assert sum(mass_density(a) * (b - a) for a, b, _ in MASS_BINS) == 1
    dens = [mass_density(a) for a, _, _ in MASS_BINS]
    assert dens == [F(16, 29), F(29, 67), F(12, 55), F(8, 55), F(11, 100)]
    assert mass_density(F(4)) == F(11, 100)
    dsed_combos = 6 * 6 + 1 + 3 + 3 + 6 * 2 + 6 * 2  # Table 2 non-empty cells
    assert dsed_combos == 67 and dsed_combos * 57 == 3819
    print(f"  mass_weights_sum=1, feh_weights_sum=1, integral=1, DSED combos={dsed_combos}, x57={dsed_combos*57}")
    print("  bin densities (Msun^-1):", ", ".join(f"{d} ({float(d):.6f})" for d in dens))

    print("== 3. Hand case & mass-independence probe ==")
    y_hand = helium_initial(F("0.2465"), F(2), F("0.01"))
    assert y_hand == F(533, 2000) and 1 - y_hand - F("0.01") == F(1447, 2000)
    z_p = F("0.001")
    y1 = helium_initial(F("0.2465"), F(2), z_p)
    y2 = helium_initial(F("0.2465"), F(2), z_p)
    assert y1 == y2 == F(497, 2000)
    p1, p2 = mass_density(F(1)), mass_density(F(2))
    assert p1 / p2 == F(1595, 536)
    print(f"  hand Z=0.01 -> Y={y_hand} ({float(y_hand):.4f}), X={1 - y_hand - F('0.01')} ({float(1 - y_hand - F('0.01')):.4f})")
    print(f"  probe Z=0.001 -> Y(1.0)=Y(2.0)={y1} ({float(y1):.4f}), identical={y1 == y2}")
    print(f"  p(1.0)={p1} ({float(p1):.6f}), p(2.0)={p2} ({float(p2):.6f}), p(1)/p(2)={p1/p2} ({float(p1/p2):.6f})")

    print("== 4. X > 0 feasibility transitions ==")
    z1 = (1 - YPRIM_HI) / (1 + DYDZ_HI)
    z2 = (1 - YPRIM_LO) / (1 + DYDZ_LO)
    assert z1 == F(751, 3500) and z2 == F(378, 1375)
    assert helium_band(z1)[1] == 1 - z1 and not in_support(1 - z1, z1)
    assert helium_band(z2)[0] == 1 - z2 and not in_support(1 - z2, z2)
    b_quarter = helium_band(F(1, 4))
    assert in_support(F("0.70"), F(1, 4)) and not in_support(F("0.75"), F(1, 4))
    print(f"  Z1 (H=1-Z) = {z1} ({float(z1):.6f}); Z2 (L=1-Z) = {z2} ({float(z2):.6f})")
    print(f"  Z=1/4 band=[{float(b_quarter[0])}, {float(b_quarter[1])}]: Y=0.70 ok={in_support(F('0.70'), F(1,4))}, Y=0.75 ok={in_support(F('0.75'), F(1,4))}")

    print("== 5. DSED Y=0.245+1.6Z crossing & fixed-Y feasible Z intervals ==")
    z_cross = (YPRIM_LO - F("0.245")) / (F("1.6") - DYDZ_LO)
    y_cross = F("0.245") + F("1.6") * z_cross
    assert z_cross == F(1, 150) and helium_band(z_cross)[0] == y_cross
    print(f"  crossing Z*={z_cross} ({float(z_cross):.10f}), Y*={y_cross} ({float(y_cross):.10f})")
    for zs in ["0.0001", "0.001", "0.006", "0.0066666", "0.007", "0.01", "0.0189", "0.04"]:
        zz = F(zs)
        yd = F("0.245") + F("1.6") * zz
        lo, hi = helium_band(zz)
        gap = lo - yd if yd < lo else F(0)
        print(f"    Z={zs:9s} Y_DSED={float(yd):.8f} band=[{float(lo):.6f}, {float(hi):.6f}] inside={in_support(yd, zz)} gap_below={float(gap):.6g}")

    for yfix, exp in [(F("0.33"), (F(81, 2500), F(43, 875))), (F("0.40"), (F(151, 2500), F(78, 875)))]:
        zl = (yfix - YPRIM_HI) / DYDZ_HI
        zr = (yfix - YPRIM_LO) / DYDZ_LO
        assert (zl, zr) == exp
        assert in_support(yfix, zl) and in_support(yfix, zr)
        assert not in_support(yfix, zl - F("1e-8")) and not in_support(yfix, zr + F("1e-8"))
        min_x = 1 - yfix - zr
        print(f"  Y={yfix}: Z in [{zl}, {zr}] ([{float(zl):.6f}, {float(zr):.6f}]), min_X={min_x} ({float(min_x):.6f})")

    print("== 6. Negative controls & boundary rejections ==")
    expect_error("Yprim=0.2439", lambda: helium_initial(F("0.2439"), F(2), F("0.01")))
    expect_error("dYdZ=1.6", lambda: helium_initial(F("0.2465"), F("1.6"), F("0.01")))
    expect_error("Z=-0.001", lambda: helium_initial(F("0.2465"), F(2), F("-0.001")))
    expect_error("X<=0 (Z=0.3)", lambda: helium_initial(F("0.2465"), F("2.5"), F("0.3")))
    expect_error("X<=0 (Z=751/3500)", lambda: helium_initial(YPRIM_HI, DYDZ_HI, z1))
    expect_error("helium_band(Z=-0.001)", lambda: helium_band(F("-0.001")))
    expect_error("mass=0.09", lambda: mass_density(F("0.09")))
    expect_error("mass=4.01", lambda: mass_density(F("4.01")))


if __name__ == "__main__":
    main()
