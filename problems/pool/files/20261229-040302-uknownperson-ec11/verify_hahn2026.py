"""Independent pure-stdlib verification script for legacy-052c59774930 (Hahn et al. 2026, ESSD 18, 4393-4423).

No author code is executed. Pure Python standard library (fractions, math).
"""

from fractions import Fraction as F
import math


def sph_to_wgs84_lat(lat_deg):
    a, f = 6378137.0, 1.0 / 298.257223563
    e2 = f * (2.0 - f)
    r = 6370997.0
    lr = math.radians(lat_deg)
    p, z = r * math.cos(lr), r * math.sin(lr)
    pg = math.atan2(z, p * (1.0 - e2))
    for _ in range(12):
        n = a / math.sqrt(1.0 - e2 * math.sin(pg) ** 2)
        h = p / math.cos(pg) - n
        pg = math.atan2(z, p * (1.0 - e2 * n / (n + h)))
    return math.degrees(pg)


def gpi_to_wgs84(gpi, n_param=1650000):
    tot = 2 * n_param + 1
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    i = gpi if gpi <= n_param else gpi - tot
    sph_lat = math.degrees(math.asin((2 * i) / tot))
    lon = (i % phi) * 360.0 / phi
    if lon > 180.0:
        lon -= 360.0
    return sph_to_wgs84_lat(sph_lat), lon


def main():
    print("== [F1] Error-propagation covariance & gauge-invariance audit (Eqs. A9-A15) ==")
    td, tw, tm, tfa = F(25), F(40), F(34), F(45)
    u = F(1, 2)
    c_ex_list, c_lit_list, c_fix_list = [], [], []
    for tref in (F(30), F(40), F(50)):
        dts = [tfa - tref, tm - tref, tfa - tref]
        dtd, dtw = td - tref, tw - tref
        mdt = sum(dts) / 3
        c_ex = (-mdt + (1 - u) * dtd + u * dtw) ** 2
        c_lit = sum(d * d for d in dts) / 9 + (1 - u) ** 2 * dtd * dtd + u * u * dtd * dtd
        c_fix = sum(d * d for d in dts) / 9 + (1 - u) ** 2 * dtd * dtd + u * u * dtw * dtw
        c_ex_list.append(c_ex)
        c_lit_list.append(c_lit)
        c_fix_list.append(c_fix)
        print(f"  theta_ref={tref}: exact={c_ex} ({float(c_ex):.4f}) lit={c_lit} ({float(c_lit):.4f}) A12fix={c_fix} ({float(c_fix):.4f})")
    print(f"  gauge swing: exact={float(max(c_ex_list)/min(c_ex_list)):.4f}x  lit={float(max(c_lit_list)/min(c_lit_list)):.4f}x  A12fix={float(max(c_fix_list)/min(c_fix_list)):.4f}x")

    esd, sd_s1, sd_s2 = 0.25, 0.015, 0.001
    v_s1, v_s2 = sd_s1 ** 2, sd_s2 ** 2
    x_s = 90.0 / 8.0

    def ssm_vars(beams, u_val, tref=40.0):
        dts = [b - tref for b in beams]
        dtd, dtw = 25.0 - tref, 40.0 - tref
        mdt = sum(dts) / 3.0
        mdt2 = sum(d * d for d in dts) / 3.0
        mdt4 = sum(d ** 4 for d in dts) / 3.0
        ds1 = -(mdt - (1 - u_val) * dtd - u_val * dtw)
        ds2 = 0.5 * (-mdt2 + (1 - u_val) * dtd ** 2 + u_val * dtw ** 2)
        v_ex = x_s ** 2 * (esd ** 2 / 3.0 + v_s1 * ds1 ** 2 + v_s2 * ds2 ** 2)
        v_b = esd ** 2 / 3.0 + v_s1 * mdt2 / 3.0 + v_s2 * mdt4 / 12.0
        vd = v_s1 * dtd ** 2 + 0.25 * v_s2 * dtd ** 4
        vw_lit = v_s1 * dtd ** 2 + 0.25 * v_s2 * dtw ** 4
        vw_fix = v_s1 * dtw ** 2 + 0.25 * v_s2 * dtw ** 4
        v_lit = x_s ** 2 * (v_b + (1 - u_val) ** 2 * vd + u_val ** 2 * vw_lit)
        v_fix = x_s ** 2 * (v_b + (1 - u_val) ** 2 * vd + u_val ** 2 * vw_fix)
        return v_ex, v_lit, v_fix

    for name, beams, uv in [
        ("wet_ref (40,40,40, u=1)", (40, 40, 40), 1.0),
        ("dry_cancel (25,25,25, u=0)", (25, 25, 25), 0.0),
        ("mid_wet_far (52,63,63, u=0.5)", (52, 63, 63), 0.5),
    ]:
        ve, vl, vf = ssm_vars(beams, uv)
        print(f"  {name}: SD_ex={math.sqrt(ve):.3f}% SD_lit={math.sqrt(vl):.3f}% (var {vl/ve:.3f}x) SD_fix={math.sqrt(vf):.3f}% (var {vf/ve:.3f}x)")

    print("  Eq.(A10) beam-only slope ratio (A10/exact or exact/A10):")
    for beams in [(25, 34, 34), (34, 45, 45), (55, 65, 65)]:
        dts = [b - 40.0 for b in beams]
        mdt = sum(dts) / 3.0
        mdt2 = sum(d * d for d in dts) / 3.0
        c_ex_s1 = mdt ** 2
        c_a10_s1 = mdt2 / 3.0
        print(f"    {beams}: exact/A10={c_ex_s1/c_a10_s1:.4f}x  A10/exact={c_a10_s1/c_ex_s1:.4f}x")

    print("\n== [F2] Eq. (2) Hamming filter vs centered radial Hamming ==")
    w0 = 0.54 - 0.46 * math.cos(0.0)
    wh = 0.54 - 0.46 * math.cos(math.pi)
    fwhm_lit_fac = math.acos(-2.0 / 23.0) / math.pi
    fwhm_rad_fac = 2.0 * fwhm_lit_fac
    print(f"  w(0)={w0:.2f}  w(X/2)={wh:.2f}  lit_width/X={fwhm_lit_fac:.6f}")
    for X, claim in [(14.0, 15.0), (24.0, 25.0)]:
        wl, wr = fwhm_lit_fac * X, fwhm_rad_fac * X
        print(f"  X={X:.0f} km (claim {claim:.0f}): lit={wl:.3f} km ({100*(wl-claim)/claim:+.1f}%)  radial={wr:.3f} km")

    print("\n== [F3] Eqs. (9)-(10) moving window vs prose ==")
    m_lo, m_hi = -21, 20
    print(f"  Eqs. (9)-(10): [{m_lo}, +{m_hi}] -> {m_hi - m_lo + 1} months inclusive (Aug 2015 -> Nov 2013..Apr 2017)")
    print(f"  Prose +/-42: [-42, +42] -> {42 - (-42) + 1} months inclusive (Aug 2015 -> Feb 2012..Feb 2019)")

    print("\n== [F4] MAD predicate on negative dB land backscatter ==")
    sample = [-12.4, -12.1, -12.0, -11.9, -11.8, -11.7, -2.0]
    med = sorted(sample)[len(sample) // 2]
    mad = sorted(abs(v - med) for v in sample)[len(sample) // 2]
    print(f"  median={med} dB  MAD={mad:.2f} dB  lit(>3*MAD)={[v for v in sample if v > 3*mad]}  centered={[v for v in sample if abs(v-med) > 3*mad]}")

    print("\n== [F5/PC1] Eq. (6) unwrapped lon & fibgrid v0.0.10 8/8 GPI check ==")
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    print(f"  N=6,600,000 max |lon_i| = {2*math.pi*6600000/phi:.3e} rad; shift@45deg={sph_to_wgs84_lat(45.0)-45.0:+.4f} deg")
    refs = [
        (1117026, 42.80, 12.35),
        (1116477, 42.77, -95.88),
        (1258693, 49.91, 19.94),
        (1259680, 49.96, 19.78),
        (1260057, 49.98, 19.35),
        (1260222, 49.99, 10.57),
        (1260311, 49.99, 12.38),
        (1260455, 50.00, 11.26),
    ]
    max_err = 0.0
    for gpi, rlat, rlon in refs:
        lat, lon = gpi_to_wgs84(gpi)
        err = max(abs(lat - rlat), abs(lon - rlon))
        max_err = max(max_err, err)
        print(f"  GPI {gpi}: ({lat:.4f}, {lon:.4f}) vs ref ({rlat:.2f}, {rlon:.2f}) err={err:.4f} deg")
    print(f"  max 8/8 GPI err = {max_err:.4f} deg")
    print("DONE.")


if __name__ == "__main__":
    main()
