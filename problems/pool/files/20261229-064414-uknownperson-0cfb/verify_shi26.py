"""Independent pure-stdlib verification of legacy-da1192296918 (Shi, An & Angelopoulos 2026).

Verifies:
1. Doppler wavenumber/wavelength mapping (cycle vs rad), 125/17.20 = 7.267 ratio,
   integer-interface truncation and overflow upper bounds.
2. Dimensionless speeds (VA/VTi, Vc/VTi) and exact Fraction dVpar^2 identity check.
3. Exact linear ideal-MHD slow-mode comparison at 83.3 deg and 81.3 deg, div B = 0,
   and full By/B0 amplitude 0.5 / sin(83.3 deg).
4. Eq. (1) extrema positions for phi = 2*pi/3 on Lx = 250 d_i.
5. Static total-pressure balance density bounds (with and without perpendicular B^2)
   and reported Fig. 2(b) tick-row calibration arithmetic.
"""

from fractions import Fraction as F
import math
import random


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def exact_slow(theta_deg, va, vc, db_b0):
    c2 = math.cos(math.radians(theta_deg)) ** 2
    a = vc * vc + va * va
    v2 = 0.5 * (a - math.sqrt(a * a - 4 * vc * vc * va * va * c2))
    v = math.sqrt(v2)
    dn = db_b0 * v2 / (v2 - c2 * vc * vc)
    dvpar = math.sqrt(c2) / v * vc * vc * dn
    return v, dn, dvpar


def solve_pressure_n(b2, gamma_i):
    lo, hi = 1e-6, 10.0
    tot = 6.0 + 0.9 + 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if 6.0 * (mid ** gamma_i) + 0.9 * mid + b2 > tot:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def main():
    # 1. Doppler wavenumber & integer interface bounds
    f_sc, v_kms, th_kv, d_i = 0.05, 290.0, 76.1, 81.0
    cos_kv = math.cos(math.radians(th_kv))
    k_cyc = f_sc / (v_kms * cos_kv)
    k_rad = 2 * math.pi * k_cyc
    lam_di = (1.0 / k_cyc) / d_i
    lx = 250.0
    k_sim = 4 * math.pi / lx
    lam_sim = 2 * math.pi / k_sim
    ratio = lam_sim / lam_di
    lx_two = 4 * math.pi / (k_rad * d_i)
    lx_mis = 4 * math.pi / (0.05)  # treating ~0.05 cycle/d_i as rad/d_i

    check(abs(k_cyc * d_i - 0.058134) < 1e-4, "k_cyc * d_i")
    check(abs(k_rad * d_i - 0.36527) < 1e-4, "k_rad * d_i")
    check(abs(lam_di - 17.2017) < 0.01, "lam_di")
    check(abs(ratio - 7.2667) < 0.01, "ratio")
    print(
        f"[CHECK 1a] cos(76.1)={cos_kv:.6f}; |k|d_i={k_cyc*d_i:.5f} cycle/d_i, k*d_i={k_rad*d_i:.5f} rad/d_i; "
        f"lam_obs={lam_di:.2f} d_i, k_sim={k_sim:.5f} rad/d_i, lam_sim={lam_sim:.1f} d_i, ratio={ratio:.3f}; "
        f"2*lam_obs={lx_two:.2f} d_i; mis-convention 4pi/0.05={lx_mis:.2f} d_i"
    )

    # Integer interface draft checks
    vcos_exact = v_kms * 1000.0 * cos_kv
    vcos_int = round(vcos_exact)
    lam_int_m = (vcos_int * 1000) // 50
    lx_int_m = 2 * lam_int_m
    combo_max = 255 * ((1 << 32) - 1) * 1000
    check(combo_max == 1095216660225000 and combo_max < (1 << 64), "combo bound < 2^64")
    # Truncation difference: (2, 1, 600) -> 2 m vs 3 m
    check(2 * (1000 // 600) == 2 and (2 * 1000) // 600 == 3, "truncation example")
    print(
        f"[CHECK 1b] vcos={vcos_exact:.4f} m/s -> {vcos_int}, lam_int={lam_int_m} m ({lam_int_m/81000:.4f} d_i), "
        f"2*lam_int={lx_int_m} m; combo_max={combo_max} < 2^64"
    )

    # 2. Speeds & exact Fraction linear identity
    va_vti = math.sqrt(2.0 / 6.0)
    vc_vti = math.sqrt(5.0 / 3.0 + 0.15)
    vc = vc_vti / va_vti
    va = 1.0
    dn_p = -0.5 * (va * va) / (vc * vc)
    dv_p = -0.5 * math.sqrt(vc * vc + va * va) * va / vc
    check(abs(va_vti - 0.5774) < 1e-3 and abs(vc_vti - 1.3478) < 1e-3, "speeds")

    random.seed(1)
    for _ in range(2000):
        va2 = F(random.randint(1, 50), random.randint(1, 50))
        vc2 = F(random.randint(1, 50), random.randint(1, 50))
        c2 = F(random.randint(1, 99), 100)
        db = F(random.randint(-50, 50), 100)
        v2 = c2 * vc2 * va2 / (vc2 + va2)
        dn_bal = -db * va2 / vc2
        check((c2 / v2) * vc2 * vc2 * dn_bal * dn_bal == db * db * (vc2 + va2) * va2 / vc2, "dVpar^2 identity")
    print(f"[CHECK 2] VA/VTi={va_vti:.4f}, Vc/VTi={vc_vti:.4f}, Vc/VA={vc:.4f}, VA^2/Vc^2={1/(vc*vc):.5f}; 2000 exact Fraction dVpar^2 checks OK")

    # 3. Exact linear slow mode comparison, div B = 0, By amplitude
    print(f"[CHECK 3a] Paper approx (dB/B0=0.5): dn/n0={dn_p:.5f}, dVpar/VA={dv_p:.5f}, |dVpar|/VTi={abs(dv_p)*va_vti:.4f}")
    for th in (83.3, 81.3):
        v, dn_e, dv_e = exact_slow(th, va, vc, 0.5)
        rel_dn = abs(dn_p - dn_e) / abs(dn_e)
        rel_dv = abs(dv_p - dv_e) / abs(dv_e)
        print(f"[CHECK 3b] Exact linear theta={th}: v_ph={v:.5f} VA, dn={dn_e:.5f} (rel={rel_dn:.3e}), dVpar={dv_e:.5f} (rel={rel_dv:.3e})")
    kpar_kperp = 1.0 / math.tan(math.radians(83.3))
    bx = 0.5 * math.cos(math.radians(83.3)) - 0.5 * kpar_kperp * math.sin(math.radians(83.3))
    by_amp = 0.5 / math.sin(math.radians(83.3))
    check(abs(bx) < 1e-15, "div B = 0")
    print(f"[CHECK 3c] cot(83.3)={kpar_kperp:.5f}, dBperp={0.5*kpar_kperp:.5f} B0, divB={bx:.3e}, By_amp={by_amp:.5f} B0, 0.5*sin(83.3)={0.5*math.sin(math.radians(83.3)):.4f}")

    # 4. Eq. (1) extrema with phi = 2*pi/3
    phi = 2 * math.pi / 3
    peaks = sorted(round(((2 * math.pi * n - phi) * lx / (4 * math.pi)) % lx, 2) for n in range(2))
    troughs = sorted(round(((math.pi + 2 * math.pi * n - phi) * lx / (4 * math.pi)) % lx, 2) for n in range(2))
    check(peaks == [83.33, 208.33] and troughs == [20.83, 145.83], "Eq.1 extrema")
    print(f"[CHECK 4] Eq.(1) phi=2pi/3: maxima={peaks}, minima={troughs} d_i")

    # 5. Static pressure-balance bounds & Fig. 2(b) tick arithmetic
    cot2 = 0.25 * (kpar_kperp ** 2)
    for gi in (1.0, 5.0 / 3.0):
        b_lo = solve_pressure_n(2.25, gi)
        b_hi = solve_pressure_n(0.25, gi)
        p_lo = solve_pressure_n(2.25 + cot2, gi)
        p_hi = solve_pressure_n(0.25 + cot2, gi)
        print(f"[CHECK 5a] gamma={gi:.3f}: bare=[{b_lo:.5f}, {b_hi:.5f}], +perp_B^2({cot2:.5f})=[{p_lo:.5f}, {p_hi:.5f}]")
    # Check tick calibration arithmetic reported for Fig. 2(b)
    per = (518.0 - 375.0) / 0.8
    n_max_cal = 1.4 - (391.0 - 375.0) / per
    n_min_cal = 1.4 - (501.0 - 375.0) / per
    print(f"[CHECK 5b] Fig.2(b) tick-row arithmetic: max={n_max_cal:.3f}, min={n_min_cal:.3f}; 0.5/(Vc/VTi)^2={0.5/(vc_vti**2):.4f} (using 1.3: {0.5/1.69:.4f})")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
