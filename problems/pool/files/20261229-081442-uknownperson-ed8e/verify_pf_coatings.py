"""Independent verification of Coatings 2025 15(6) 679 and PMC12895412 (ACS AEM 2026).

Checks legacy-7231c955a716 without executing any author code:
- Contract positive/negative cases with exact Fractions
- Table 1 resistivity vs electrical conductivity header mismatch (PF error factor ~7.43e11)
- Symbolic proof (SymPy) and 1,000 exact-rational tests of Eq. (3)-(5) & (8)
- Sec. 4 HMS @ 150 C inferred Sp, Sn, STC, Eq. (8) slope interval, population vs sample SD
- Comparison paper (PMC12895412) Table 1 PF ratios, rounding intervals, joint constraint,
  prose averages (2.47 uW/(K^2 m), 1.46x, 191.03 uV/K, 33.45 S/m)
- Also checks ITS-90 Type K standard polynomial (not fetched from live NIST table; noted clearly)
"""

from fractions import Fraction as F
from itertools import product
import math
import random
import sympy as sp


def pf_exact(S_v_per_k, sigma_s_per_m):
    S = F(S_v_per_k)
    sig = F(sigma_s_per_m)
    if sig <= 0:
        raise ValueError("sigma must be > 0 S/m")
    if abs(S) > F(1, 1000):
        raise ValueError("|S| exceeds 1e-3 V/K guard")
    return S * S * sig


def sigma_4probe(I_A, U_V, D_m, w_m, t_m):
    I, U, D, w, t = map(F, (I_A, U_V, D_m, w_m, t_m))
    if not (D > 0 and w > 0 and t > 0):
        raise ValueError("D, w, t must be > 0 m")
    if U == 0 or I * U <= 0:
        raise ValueError("I*U must be > 0")
    return (I / U) * D / (w * t)


def main():
    print("== 1. Contract positive & Table 1 unit-mismatch cases ==")
    pf_p = pf_exact(F(100, 10**6), 10**5)
    pf_n = pf_exact(F(-100, 10**6), 10**5)
    print(f"  S=+-100 uV/K, sigma=1e5 S/m: PF={pf_p} W/(m K^2) = {float(pf_p*1e3):.4f} mW/(m K^2), sym={pf_p==pf_n}")
    s4 = sigma_4probe(F(1, 100), F(1, 1000), F(1, 100), F(2, 100), F(2, 10**4))
    print(f"  4-probe positive: sigma={s4} S/m")

    rho_cr = F(116, 10**8)
    rho_cr_lit = F(110, 10**8)
    rho_ni = F(757, 10**10)
    rho_ni_lit = F(699, 10**10)
    sig_cr = 1 / rho_cr
    print(f"  Cr20Ni80 rho={float(rho_cr):.2e} Ohm*m -> sigma={sig_cr} = {float(sig_cr):.2f} S/m, "
          f"rel_dev={(float((rho_cr-rho_cr_lit)/rho_cr_lit))*100:.2f}%")
    print(f"  Ni rho={float(rho_ni):.2e} Ohm*m -> sigma={float(1/rho_ni):.2f} S/m, "
          f"rel_dev={(float((rho_ni-rho_ni_lit)/rho_ni_lit))*100:.2f}%")
    pf_bad = pf_exact(F(100, 10**6), rho_cr)
    pf_ok = pf_exact(F(100, 10**6), sig_cr)
    print(f"  Cr20Ni80 rho mistakenly passed as sigma: PF_bad={float(pf_bad):.4e} vs PF_ok={float(pf_ok):.6e}, "
          f"ratio={float(pf_ok/pf_bad):.4f}")

    print("\n== 2. Symbolic + exact-rational proof of Eq. (3)-(5) & (8) ==")
    S, Sp, Sn, dT = sp.symbols("S Sp Sn dT")
    Up = -dT * (S - Sp)
    Un = -dT * (S - Sn)
    STC = Sp - Sn
    eq5_diff = sp.simplify((-Un / (Up - Un) * STC + Sn) - S)
    eq8_diff = sp.simplify((STC / (1 - Up / Un) + Sn) - S)
    print(f"  SymPy eq5_diff={eq5_diff}, eq8_diff={eq8_diff}")
    rng = random.Random(20250679)
    n_ok5 = n_ok8 = n_tot = 0
    for _ in range(1000):
        s_v = F(rng.randint(-400, 400), 13)
        sp_v = F(rng.randint(-60, 60), 5)
        sn_v = F(rng.randint(-60, 60), 7)
        if sp_v == sn_v or s_v == sn_v:
            continue
        dt_v = F(rng.randint(1, 25))
        n_tot += 1
        up_v = -dt_v * (s_v - sp_v)
        un_v = -dt_v * (s_v - sn_v)
        stc_v = sp_v - sn_v
        n_ok5 += int(-un_v / (up_v - un_v) * stc_v + sn_v == s_v)
        n_ok8 += int(stc_v / (1 - up_v / un_v) + sn_v == s_v)
    print(f"  exact rational draws={n_tot}, eq5_ok={n_ok5}, eq8_ok={n_ok8}")

    print("\n== 3. Sec. 4 HMS coating @ 150 C ==")
    S6, S7, S8 = F("128.64"), F("127.37"), F("132.35")
    kp, kn = F("-105"), F("-145")  # uV/K (converted from mV/K)
    Sp_inf = S6 + kp
    Sn_inf = S7 + kn
    STC_inf = Sp_inf - Sn_inf
    print(f"  inferred Sp={float(Sp_inf):.2f}, Sn={float(Sn_inf):.2f}, STC={float(STC_inf):.2f} uV/K")
    print(f"  kp/kn = {float(kp/kn):.6f}")
    print(f"  Eq.8 with slope=0.727 -> {float(STC_inf/(1-F('0.727'))+Sn_inf):.3f} uV/K (reported 132.35, diff +1.192)")
    print(f"  Eq.8 with slope=kp/kn -> {float(STC_inf/(1-kp/kn)+Sn_inf):.3f} uV/K")
    print(f"  Eq.8 slope needed for 132.35 -> {float(1 - STC_inf/(S8 - Sn_inf)):.5f}")
    print(f"  Eq.8 with 0.727 read as dUn/dUp -> {float(STC_inf/(1-1/F('0.727'))+Sn_inf):.3f} uV/K (wrong sign!)")

    lo = hi = None
    for dp in (F("-0.5"), F("0.5")):
        for dn in (F("-0.5"), F("0.5")):
            for sl in (F("0.7265"), F("0.7275")):
                spx, snx = S6 + kp + dp, S7 + kn + dn
                v = (spx - snx) / (1 - sl) + snx
                lo = v if lo is None or v < lo else lo
                hi = v if hi is None or v > hi else hi
    print(f"  rounding interval over +-0.0005 mV/K & +-0.0005 slope: [{float(lo):.2f}, {float(hi):.2f}] uV/K")

    poly_c = [18.123, 1.6420e-2, -2.6611e-4, 1.1925e-6, -2.1104e-9, 1.6948e-12, -5.1597e-16]
    sn_poly = lambda T: sum(c * (T ** i) for i, c in enumerate(poly_c))
    print(f"  paper Sn_poly(150)={sn_poly(150.0):.4f}, Sn_poly(423.15)={sn_poly(423.15):.4f} uV/K")

    vals = [128.64, 127.37, 132.35]
    mu = sum(vals) / 3.0
    sd_pop = math.sqrt(sum((v - mu) ** 2 for v in vals) / 3.0)
    sd_samp = math.sqrt(sum((v - mu) ** 2 for v in vals) / 2.0)
    print(f"  mean={mu:.3f}, pop_sd={sd_pop:.3f} (paper: 2.11), sample_sd={sd_samp:.3f}")

    # Standard ITS-90 Type K coefficients (not directly retrieved from live NIST page)
    c_k = [
        -0.176004136860e-01, 0.389212049750e-01, 0.185587700320e-04,
        -0.994575928740e-07, 0.318409457190e-09, -0.560728448890e-12,
        0.560750590590e-15, -0.320207200030e-18, 0.971511471520e-22,
        -0.121047212750e-25,
    ]
    a0, a1, a2 = 0.118597600000, -0.118343200000e-03, 126.9686
    E_k = lambda t: sum(ci * t ** i for i, ci in enumerate(c_k)) + a0 * math.exp(a1 * (t - a2) ** 2)
    h = 1e-3
    stc_k = (E_k(150.0 + h) - E_k(150.0 - h)) / (2 * h) * 1000.0
    sn_150 = -sn_poly(150.0)
    print(f"  ITS-90 K ref: E(100)={E_k(100):.4f}, E(150)={E_k(150):.4f}, E(200)={E_k(200):.4f} mV, "
          f"STC(150)={stc_k:.3f} uV/K")
    print(f"    Eq.8(0.727)={stc_k/(1-0.727)+sn_150:.3f}, Eq.7(Sn+145)={sn_150+145:.3f}, "
          f"Eq.6(STC+Sn+105)={stc_k+sn_150+105:.3f} uV/K")

    print("\n== 4. Comparison paper Table 1 (ACS AEM 2026, PMC12895412) ==")
    rows = [
        ("S1-BMII", "-207.95", "-184.59", "31.80", "57.34", "1.42", "-11.23", "80.31"),
        ("S2-BMII", "-186.81", "-180.51", "57.00", "91.25", "1.50", "-3.37", "60.08"),
        ("S1-BMITFSI", "-179.98", "-173.41", "9.93", "11.21", "1.05", "-3.65", "12.89"),
        ("S2-BMITFSI", "-189.41", "-183.81", "35.07", "33.03", "0.89", "-2.95", "-5.81"),
    ]
    d = F(5, 1000)
    pf_after_list = []
    ratios_list = []
    for name, Sb, Sa, sb, sa, tr, tdS, tds in rows:
        Sb_f, Sa_f, sb_f, sa_f = F(Sb), F(Sa), F(sb), F(sa)
        pb = pf_exact(Sb_f / 10**6, sb_f)
        pa = pf_exact(Sa_f / 10**6, sa_f)
        pf_after_list.append(pa)
        ratios_list.append(pa / pb)
        ds_pct = (Sa_f / Sb_f - 1) * 100
        dsig_pct = (sa_f / sb_f - 1) * 100
        corners = [
            ((abs(Sa_f) + e[1]) ** 2 * (sa_f + e[3])) / ((abs(Sb_f) + e[0]) ** 2 * (sb_f + e[2]))
            for e in product((-d, d), repeat=4)
        ]
        print(f"  {name:10s}: PF_b={float(pb)*1e6:.4f}, PF_a={float(pa)*1e6:.4f} uW/(m K^2), "
              f"ratio={float(pa/pb):.4f} [{float(min(corners)):.5f},{float(max(corners)):.5f}] (tbl {tr}), "
              f"dS%={float(ds_pct):.4f} (tbl {tdS}), dsig%={float(dsig_pct):.4f} (tbl {tds})")

    # Prose averages
    mean_pf_bmii = (pf_after_list[0] + pf_after_list[1]) / 2
    bmii_corners = [
        ((F("184.59") + e[0]) ** 2 * (F("57.34") + e[1]) + (F("180.51") + e[2]) ** 2 * (F("91.25") + e[3])) / 2 / 10**6
        for e in product((-d, d), repeat=4)
    ]
    print(f"  mean PF after BMII: {float(mean_pf_bmii)*1e6:.4f} [{float(min(bmii_corners)):.5f},{float(max(bmii_corners)):.5f}] (text: 2.47)")
    print(f"  mean ratio BMII: {float((ratios_list[0]+ratios_list[1])/2):.4f} (text: 1.46)")
    mean_S_b = sum(F(x) for x in ("207.95", "186.81", "179.98", "189.41")) / 4
    mean_sig_b = sum(F(x) for x in ("31.80", "57.00", "9.93", "35.07")) / 4
    print(f"  mean |S| before: {float(mean_S_b):.4f} (text: 191.03); mean sigma before: {float(mean_sig_b):.4f} (text: 33.45)")

    # Joint rounding check for S2-BMII
    a, b, u, v = map(F, ("186.806", "180.514", "56.996", "91.254"))
    r_int = (b / a) ** 2 * v / u
    dsig_int = (v / u - 1) * 100
    r_upper_pct = F("0.96635") ** 2 * F("1.60085")
    print(f"  S2-BMII interior point ratio={float(r_int):.7f} (rounds to 1.50), dsig%={float(dsig_int):.5f}% (not 60.08%)")
    print(f"  S2-BMII upper bound if dS%=-3.37% & dsig%=60.08%: {float(r_upper_pct):.7f} (< 1.495)")


if __name__ == "__main__":
    main()
