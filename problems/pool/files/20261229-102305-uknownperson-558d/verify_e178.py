"""Independent verification of pulsar mass-function and inclination feasibility claims
for M10A (Wang et al., arXiv:2611.02397v1) and M92B (Yin et al., arXiv:2606.15639v1).
Standard library only. Zero network calls, zero local paths.
"""

from fractions import Fraction
import math

# Constants stated in Wang et al. (2026) §III
T_SUN = 4.925490947e-6  # s
DAY = 86400.0
JULIAN_YEAR = 365.25 * DAY
DEG2RAD = math.pi / 180.0

# Table 1 inputs — M10A (arXiv:2611.02397v1)
m10a_pb_d = 37.3986270
m10a_x = 14.246407
m10a_e = 0.1192287
m10a_f_hz = 211.23477609966
m10a_fdot = 1.542e-16
m10a_omdot_vals = [
    ("Table 1 (fixed parallax, fit PM)", 0.00090, 0.00013),
    ("unconstrained", 0.00101, 0.00011),
    ("fixed GC parallax & PM", 0.00079, 0.00011),
]

# Table 1 inputs — M92B (arXiv:2606.15639v1)
m92b_pb_d = 2.294099062
m92b_pb_err = 1e-9
m92b_x = 2.591407
m92b_x_err = 3e-6


def mass_function(x_lts, pb_days, t_sun=T_SUN):
    pb_s = pb_days * DAY
    return 4.0 * math.pi**2 * x_lts**3 / (pb_s**2 * t_sun)


def mtot_from_omdot(omdot_deg_yr, e, pb_days, t_sun=T_SUN):
    omdot_rad_s = omdot_deg_yr * DEG2RAD / JULIAN_YEAR
    pb_s = pb_days * DAY
    return (1.0 / t_sun) * ((omdot_rad_s / 3.0) * (1.0 - e**2)) ** 1.5 * (pb_s / (2.0 * math.pi)) ** 2.5


def mc_from_mp(f_val, mp, sin_i=1.0):
    # Solve (mc * sin_i)^3 - f * (mp + mc)^2 = 0 by bisection on (0, 100)
    lo, hi = 0.0, 100.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if (mid * sin_i) ** 3 < f_val * (mp + mid) ** 2:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def round_half_even(x, ndigits):
    return f"{x:.{ndigits}f}"


def main():
    print("=== 1. M10A derived timing parameters ===")
    f_m10a = mass_function(m10a_x, m10a_pb_d)
    pdot_m10a = -m10a_fdot / (m10a_f_hz**2)
    print(f"f_M = {f_m10a:.12f} Msun (paper: 0.0022196651(14))")
    print(f"Pdot = {pdot_m10a:.6e} s/s (paper: -3.456(11)e-21)")

    print("\n=== 2. M10A total mass from omdot (Eq. 1) ===")
    for label, od, od_err in m10a_omdot_vals:
        mt = mtot_from_omdot(od, m10a_e, m10a_pb_d)
        sig_lin = 1.5 * mt * (od_err / od)
        mt_lo_direct = mtot_from_omdot(od - od_err, m10a_e, m10a_pb_d)
        mt_hi_direct = mtot_from_omdot(od + od_err, m10a_e, m10a_pb_d)
        print(
            f"{label}: omdot={od:.5f}({round(od_err*1e5)}) -> "
            f"Mtot={mt:.4f} +/- {sig_lin:.4f} (lin), "
            f"direct=[{mt_lo_direct:.4f}, {mt_hi_direct:.4f}]"
        )

    print("\n=== 3. M10A Mc,min at i=90 deg ===")
    for mt in [1.9, 2.5, 3.1]:
        mc = (f_m10a * mt**2) ** (1.0 / 3.0)
        print(f"Mtot={mt:.1f} -> Mc,min={mc:.6f}, Mp,max={mt - mc:.6f}")

    # Linear error propagation directly onto Mc from Mtot = 2.5(6)
    mc_25 = (f_m10a * 2.5**2) ** (1.0 / 3.0)
    mc_lin_lo = mc_25 * (1.0 - (2.0 / 3.0) * (0.6 / 2.5))
    print(f"Linear prop Mtot=2.5+/-0.6 to Mc: {mc_lin_lo:.6f}")

    # Interval of Mtot giving rounded Mc,min == 0.20 i.e. [0.195, 0.205)
    mt_0195 = math.sqrt(0.195**3 / f_m10a)
    mt_0205 = math.sqrt(0.205**3 / f_m10a)
    print(f"Mtot giving Mc,min in [0.195, 0.205): [{mt_0195:.4f}, {mt_0205:.4f})")

    # Unrounded Table 1 omdot = 0.00090(13) -> test 0.000896(134)
    mt_ur = mtot_from_omdot(0.000896, m10a_e, m10a_pb_d)
    sig_ur = 1.5 * mt_ur * (0.000134 / 0.000896)
    mc_ur_lo = (f_m10a * (mt_ur - sig_ur) ** 2) ** (1.0 / 3.0)
    print(f"Example 0.000896(134): Mtot={mt_ur:.4f} +/- {sig_ur:.4f}, lo={mt_ur - sig_ur:.4f}, hi={mt_ur + sig_ur:.4f}, Mc,lo={mc_ur_lo:.4f}, hi-lo={mt_ur + sig_ur - mc_ur_lo:.4f}")

    # Grid over 10^-7 rounding box around 0.00090(13): omdot in [0.0008950, 0.0009049], sig in [0.0001250, 0.0001349]
    lin_20 = 0
    dir_20 = 0
    total = 0
    for i_od in range(100):
        od = 0.0008950 + i_od * 1e-7
        for i_s in range(100):
            sg = 0.0001250 + i_s * 1e-7
            total += 1
            mt = mtot_from_omdot(od, m10a_e, m10a_pb_d)
            ml_lin = mt - 1.5 * mt * (sg / od)
            mc_lin = (f_m10a * ml_lin**2) ** (1.0 / 3.0)
            if 0.195 <= mc_lin < 0.205:
                lin_20 += 1
            ml_dir = mtot_from_omdot(od - sg, m10a_e, m10a_pb_d)
            mc_dir = (f_m10a * ml_dir**2) ** (1.0 / 3.0)
            if 0.195 <= mc_dir < 0.205:
                dir_20 += 1
    print(f"10^-7 grid ({total} pairs): linear-prop gives 0.20 in {lin_20} cases; direct (omdot-sig) gives 0.20 in {dir_20} cases")

    print("\n=== 3b. Direct omdot-sig example at 0.00077 ===")
    mt_77 = mtot_from_omdot(0.00077, m10a_e, m10a_pb_d)
    mc_77 = (f_m10a * mt_77**2) ** (1.0 / 3.0)
    print(f"omdot=0.00077 -> Mtot={mt_77:.4f}, Mc,min={mc_77:.4f}")

    print("\n=== 3c. Linear prop from printed 0.00090, 0.00013 ===")
    mt_90 = mtot_from_omdot(0.00090, m10a_e, m10a_pb_d)
    sig_90 = 1.5 * mt_90 * (0.00013 / 0.00090)
    mc_90_lo = (f_m10a * (mt_90 - sig_90) ** 2) ** (1.0 / 3.0)
    print(f"0.00090(13) lin: Mtot={mt_90:.4f} +/- {sig_90:.4f}, Mc,lo={mc_90_lo:.4f}")

    print("\n=== 4. M92B mass function and companion mass ===")
    f_m92b = mass_function(m92b_x, m92b_pb_d)
    f_m92b_low_round = mass_function(m92b_x - 0.5e-6, m92b_pb_d + 0.5e-9)
    f_m92b_low_1sig = mass_function(m92b_x - m92b_x_err, m92b_pb_d + m92b_pb_err)
    f_m92b_printed = 0.0035502
    print(f"f_M92B (computed, T_sun=4.925490947e-6) = {f_m92b:.12f}")
    print(f"f_M92B (x-0.5e-6, Pb+0.5e-9)            = {f_m92b_low_round:.12f}")
    print(f"f_M92B (x-1sig,   Pb+1sig)              = {f_m92b_low_1sig:.12f}")
    # Check CODATA 2018 G * M_sun / c^3
    t_sun_codata = 6.67430e-11 * 1.98847e30 / (299792458.0**3)
    f_m92b_codata = mass_function(m92b_x, m92b_pb_d, t_sun=t_sun_codata)
    print(f"T_sun (G=6.67430e-11, Msun=1.98847e30)  = {t_sun_codata*1e6:.9f} us -> f_M92B = {f_m92b_codata:.12f}")
    print(f"M92B Mc(90 deg) printed f = {mc_from_mp(f_m92b_printed, 1.35, 1.0):.6f}")
    print(f"M92B Mc(90 deg) comp    f = {mc_from_mp(f_m92b, 1.35, 1.0):.6f}")
    print(f"M92B Mc(60 deg) printed f = {mc_from_mp(f_m92b_printed, 1.35, math.sin(math.pi/3)):.6f}")
    print(f"M92B Mc(60 deg) comp    f = {mc_from_mp(f_m92b, 1.35, math.sin(math.pi/3)):.6f}")

    print("\n=== 5. Exact rational feasibility tests at m = 0.210 Msun ===")
    m = Fraction(210, 1000)
    f10 = Fraction(round(f_m10a * 1e12), 10**12)
    f92 = Fraction(round(f_m92b * 1e12), 10**12)
    for label, f_q, mt_q in [
        ("M10A Mtot=2.5", f10, Fraction(25, 10)),
        ("M10A Mtot=1.9", f10, Fraction(19, 10)),
        ("M92B Mp=1.35 (T=1.35+0.210)", f92, Fraction(135, 100) + m),
    ]:
        lhs = f_q * mt_q**2
        rhs = m**3
        print(f"{label}: f*M^2={float(lhs):.6f}, m^3={float(rhs):.6f}, feasible={lhs <= rhs}")

    # Millesimal grid minimum feasible companion mass for M10A Mtot = 2.5
    c_min = next(c for c in range(1, 2500) if f10 * Fraction(25, 10)**2 <= Fraction(c, 1000)**3)
    print(f"M10A Mtot=2.5 millesimal min feasible c = {c_min} (Mc = {c_min/1000:.3f})")

    print("\n=== 6. u64 bounds & synthetic boundary ===")
    lhs_max = (2**32 - 1) * 3300**2
    rhs_max = 10**7 * 1900**3
    print(f"LHS_max = {lhs_max:,} (fits u64={lhs_max < 2**64})")
    print(f"RHS_max = {rhs_max:,} (fits u64={rhs_max < 2**64})")
    for f_int, t_int, c_int in [(20_000_000, 2000, 200), (20_000_001, 2000, 200)]:
        l = f_int * t_int**2
        r = 10**7 * c_int**3
        print(f"({f_int}, {t_int}, {c_int}): {l} <= {r} -> {l <= r}")

    print("\n=== 7. Legacy sensitivity check (3.14 - Mc(3.14)) ===")
    mc_314 = (f_m10a * 3.14**2) ** (1.0 / 3.0)
    print(f"Mtot=3.14 -> Mc={mc_314:.6f}, Mp={3.14 - mc_314:.6f}")

    # Verify M10A 34902 check? Also check legacy script's exact number of grid cases just in case
    print("\n=== 8. M92B inverse bracket check ===")
    for angle_name, s6 in [("90 deg", Fraction(1, 1)), ("60 deg", Fraction(27, 64))]:
        def check_mc(f_q, c_val):
            m_q = Fraction(c_val, 1_000_000)
            return m_q**6 * s6 >= (f_q * (Fraction(135, 100) + m_q)**2)**2
        lo_c = next(c for c in range(200_000, 260_000) if check_mc(f92, c))
        print(f"M92B {angle_name} (computed f): first feasible 1e-6 Msun = {lo_c/1e6:.6f} (prev={(lo_c-1)/1e6:.6f})")
        lo_p = next(c for c in range(200_000, 260_000) if check_mc(Fraction(35502, 10_000_000), c))
        print(f"M92B {angle_name} (printed  f): first feasible 1e-6 Msun = {lo_p/1e6:.6f} (prev={(lo_p-1)/1e6:.6f})")


if __name__ == "__main__":
    main()
