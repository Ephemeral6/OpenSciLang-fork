"""Independent verification of optical air mass calculations (Eq. 5 of Lopez-Solano et al., 2018)."""

import math


def air_mass(sza_deg: float, h_km: float, r_earth_km: float = 6370.0) -> float:
    """Compute m = 1 / cos(arcsin(k * sin(SZA))) with k = R / (R + h)."""
    k = r_earth_km / (r_earth_km + h_km)
    sin_z = math.sin(math.radians(sza_deg))
    sin_theta = k * sin_z
    # Algebraic check: cos(arcsin(x)) = sqrt(1 - x^2)
    m_trig = 1.0 / math.cos(math.asin(sin_theta))
    m_alg = 1.0 / math.sqrt(1.0 - sin_theta * sin_theta)
    assert abs(m_trig - m_alg) <= 1e-13 * max(1.0, m_trig), f"Mismatch: {m_trig} vs {m_alg}"
    return m_trig


def bisect_root(fn, lo: float, hi: float, tol: float = 1e-13, max_iter: int = 200) -> float:
    f_lo = fn(lo)
    f_hi = fn(hi)
    if f_lo * f_hi > 0:
        raise ValueError(f"Root not bracketed: fn({lo})={f_lo}, fn({hi})={f_hi}")
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        f_mid = fn(mid)
        if abs(f_mid) < tol or 0.5 * (hi - lo) < tol:
            return mid
        if f_lo * f_mid <= 0:
            hi, f_hi = mid, f_mid
        else:
            lo, f_lo = mid, f_mid
    return 0.5 * (lo + hi)


def main() -> None:
    print("=== Positive / sanity controls ===")
    # At SZA = 0, m must be 1 for all altitudes
    for h in (0.0, 5.0, 22.0):
        assert abs(air_mass(0.0, h) - 1.0) < 1e-15
    # At h = 0, m = sec(SZA)
    for z in (30.0, 60.0, 70.0, 75.0):
        expected = 1.0 / math.cos(math.radians(z))
        assert abs(air_mass(z, 0.0) - expected) < 1e-14
    print("SZA=0 -> m=1 for h=0,5,22 km: PASS")
    print("h=0 -> m=sec(SZA) at 30,60,70,75 deg: PASS")
    # Limit as R -> infinity (plane-parallel): m -> sec(SZA)
    m_inf = air_mass(70.0, 22.0, r_earth_km=1e12)
    print(f"Plane-parallel limit check (R=1e12 km, SZA=70, h=22): {m_inf:.12f} vs sec(70)={1/math.cos(math.radians(70)):.12f}")

    print("\n=== Main values at SZA = 70 deg (R = 6370 km) ===")
    m_o = air_mass(70.0, 22.0)
    m_r = air_mass(70.0, 5.0)
    m_0 = air_mass(70.0, 0.0)
    print(f"m_o (h=22 km) = {m_o:.9f}")
    print(f"m_R (h=5 km)  = {m_r:.9f}")
    print(f"m_0 (h=0 km)  = {m_0:.9f}")
    print(f"(m_R - m_o) / m_R         = {100.0 * (m_r - m_o) / m_r:.6f}%")
    print(f"(m_R - m_o) / m_o         = {100.0 * (m_r - m_o) / m_o:.6f}%")
    print(f"(m_R - m_o) / mean(mR,mo) = {100.0 * (m_r - m_o) / (0.5 * (m_r + m_o)):.6f}%")
    print(f"(m_0 - m_R) / m_0         = {100.0 * (m_0 - m_r) / m_0:.6f}%")
    print(f"(m_0 - m_R) / m_R         = {100.0 * (m_0 - m_r) / m_r:.6f}%")
    print(f"(m_0 - m_o) / m_0         = {100.0 * (m_0 - m_o) / m_0:.6f}%")

    print("\n=== Reference value at SZA = 60 deg ===")
    mo60 = air_mass(60.0, 22.0)
    mr60 = air_mass(60.0, 5.0)
    print(f"m_o(60) = {mo60:.9f}, m_R(60) = {mr60:.9f}")
    print(f"(m_R - m_o) / m_o at 60 deg = {100.0 * (mr60 - mo60) / mo60:.6f}%")
    print(f"(m_R - m_o) / m_R at 60 deg = {100.0 * (mr60 - mo60) / mr60:.6f}%")

    print("\n=== Sensitivity to Earth radius at SZA = 70 deg ===")
    for r in (6356.8, 6370.0, 6371.0, 6378.1):
        mo_r = air_mass(70.0, 22.0, r)
        mr_r = air_mass(70.0, 5.0, r)
        print(f"R = {r:6.1f} km: (m_R - m_o)/m_R = {100.0 * (mr_r - mo_r) / mr_r:.6f}%")

    print("\n=== Sensitivity to SZA +- 0.5 deg around 70 deg ===")
    for z in (69.5, 70.0, 70.5):
        mo_z = air_mass(z, 22.0)
        mr_z = air_mass(z, 5.0)
        print(f"SZA = {z:4.1f} deg: m_o = {mo_z:.6f}, m_R = {mr_z:.6f}, (m_R - m_o)/m_R = {100.0 * (mr_z - mo_z) / mr_z:.6f}%")

    print("\n=== Filter limit m_o = 3.5 ===")
    z_lim = bisect_root(lambda z: air_mass(z, 22.0) - 3.5, 60.0, 85.0)
    mo_l = air_mass(z_lim, 22.0)
    mr_l = air_mass(z_lim, 5.0)
    m0_l = air_mass(z_lim, 0.0)
    print(f"SZA at m_o=3.5 = {z_lim:.6f} deg")
    print(f"m_o = {mo_l:.9f}, m_R = {mr_l:.9f}, m_0 = {m0_l:.9f}")
    print(f"(m_R - m_o) / m_R         = {100.0 * (mr_l - mo_l) / mr_l:.6f}%")
    print(f"(m_R - m_o) / m_o         = {100.0 * (mr_l - mo_l) / mo_l:.6f}%")
    print(f"(m_R - m_o) / mean(mR,mo) = {100.0 * (mr_l - mo_l) / (0.5 * (mr_l + mo_l)):.6f}%")
    print(f"(m_0 - m_R) / m_0         = {100.0 * (m0_l - mr_l) / m0_l:.6f}%")
    print(f"(m_0 - m_R) / m_R         = {100.0 * (m0_l - mr_l) / mr_l:.6f}%")
    print(f"(m_0 - m_o) / m_0         = {100.0 * (m0_l - mo_l) / m0_l:.6f}%")

    print("\n=== Where (m_R - m_o) / m_R = 1% ===")
    z_1pct = bisect_root(lambda z: (air_mass(z, 5.0) - air_mass(z, 22.0)) / air_mass(z, 5.0) - 0.01, 10.0, 80.0)
    print(f"SZA where (m_R - m_o)/m_R = 1%: {z_1pct:.6f} deg (m_o = {air_mass(z_1pct, 22.0):.6f}, m_R = {air_mass(z_1pct, 5.0):.6f})")

    z_1pct_mo = bisect_root(lambda z: (air_mass(z, 5.0) - air_mass(z, 22.0)) / air_mass(z, 22.0) - 0.01, 10.0, 80.0)
    print(f"SZA where (m_R - m_o)/m_o = 1%: {z_1pct_mo:.6f} deg (m_o = {air_mass(z_1pct_mo, 22.0):.6f}, m_R = {air_mass(z_1pct_mo, 5.0):.6f})")

    # Negative check: where m_R = 3.5 instead of m_o = 3.5
    z_mr35 = bisect_root(lambda z: air_mass(z, 5.0) - 3.5, 60.0, 85.0)
    mo_mr35 = air_mass(z_mr35, 22.0)
    mr_mr35 = air_mass(z_mr35, 5.0)
    m0_mr35 = air_mass(z_mr35, 0.0)
    print(f"\n=== If m_R = 3.5 (for comparison) ===")
    print(f"SZA at m_R=3.5 = {z_mr35:.6f} deg, m_o={mo_mr35:.6f}, m_0={m0_mr35:.6f}")
    print(f"(m_R - m_o) / m_R = {100.0 * (mr_mr35 - mo_mr35) / mr_mr35:.6f}%")
    print(f"(m_0 - m_R) / m_0 = {100.0 * (m0_mr35 - mr_mr35) / m0_mr35:.6f}%")


if __name__ == "__main__":
    main()
