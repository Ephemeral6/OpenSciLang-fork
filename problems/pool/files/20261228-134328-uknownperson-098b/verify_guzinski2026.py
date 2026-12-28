"""Independent stdlib-only verification of legacy-8ba7c56ca43d against primary sources:
Guzinski et al. (2026), Hydrol. Earth Syst. Sci., 30, 5593-5646, DOI 10.5194/hess-30-5593-2026.
"""

from fractions import Fraction
import math


def kb(theta_rad: float, chi: float = 1.0) -> float:
    return math.sqrt(chi * chi + math.tan(theta_rad) ** 2) / (
        chi + 1.774 * (chi + 1.182) ** (-0.733)
    )


def simpson(fn, a: float, b: float, n: int = 4000) -> float:
    h = (b - a) / n
    s = fn(a) + fn(b)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * fn(a + i * h)
    return s * h / 3.0


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2.0 * r * math.asin(math.sqrt(a))


def half_ulp_ratio(num_s: str, den_s: str, nd_n: int, nd_d: int) -> tuple[float, float]:
    n, d = abs(Fraction(num_s)), abs(Fraction(den_s))
    hn, hd = Fraction(1, 2 * 10**nd_n), Fraction(1, 2 * 10**nd_d)
    return float((n - hn) / (d + hd)), float((n + hn) / (d - hd))


def main() -> None:
    print("=== [1] Appendix A (Eqs. A1, A4, A5) ===")
    chi = 1.0
    den_chi = chi + 1.774 * (chi + 1.182) ** (-0.733)
    def integrand_pos(psi: float) -> float:
        return math.sqrt(chi * chi * math.cos(psi) ** 2 + math.sin(psi) ** 2) * math.sin(psi) / den_chi

    kd_half = 2.0 * simpson(integrand_pos, 0.0, math.pi / 2.0)
    kd_full = 2.0 * (
        simpson(integrand_pos, 0.0, math.pi / 2.0)
        + simpson(lambda p: -integrand_pos(p), math.pi / 2.0, math.pi)
    )
    print(f"Eq.(A4) [0,pi] = {kd_full:.2e}; [0,pi/2] linear mean = {kd_half:.5f} (2/D(1)={2.0/den_chi:.5f})")

    zeta, rho_s = 0.15, 0.25
    rho_h = (1.0 - math.sqrt(zeta)) / (1.0 + math.sqrt(zeta))
    for lai in (0.01, 1.0, 4.0, 8.0):
        taud_ex = 2.0 * simpson(
            lambda p, L=lai: 0.0 if p >= math.pi / 2 - 1e-13 else math.exp(-kb(p, chi) * L) * math.sin(p) * math.cos(p),
            0.0, math.pi / 2 - 1e-12,
        )
        kd_ex = -math.log(taud_ex) / lai
        step = math.radians(5.0)
        taud_py = 2.0 * sum(
            math.exp(-kb(math.radians(a), chi) * lai) * math.cos(math.radians(a)) * math.sin(math.radians(a)) * step
            for a in range(0, 90, 5)
        )
        kd_py = -math.log(taud_py) / lai
        print(f"  LAI={lai:4.2f}: kd_exact={kd_ex:.5f}, pyTSEB_5deg={kd_py:.5f}, half_hemi={kd_half:.5f} ({100*(kd_half-kd_ex)/kd_ex:+.1f}%)")

    taud_py0 = 2.0 * sum(math.cos(math.radians(a)) * math.sin(math.radians(a)) * math.radians(5.0) for a in range(0, 90, 5))
    print(f"  pyTSEB _calc_taud(LAI=0)={taud_py0:.8f}, deficit={1.0-taud_py0:.8f}")

    kb30 = kb(math.radians(30.0), chi)
    rs30 = (2.0 * kb30 * rho_h) / (kb30 + 1.0)
    for lai in (0.0, 1.0, 8.0, 100.0):
        fact = ((rs30 - rho_s) / (rs30 * rho_s - 1.0)) * math.exp(-2.0 * math.sqrt(zeta) * kb30 * lai)
        alb_ok = (rs30 + fact) / (1.0 + rs30 * fact)
        alb_a5 = (rs30 + fact) / (1.0 + rs30 + fact)
        print(f"  Eq.(A5) NIR LAI={lai:5.1f}: true={alb_ok:.5f}, lit_A5={alb_a5:.5f} ({100*(alb_a5-alb_ok)/alb_ok:+.2f}%)")

    kb75 = kb(math.radians(75.0), chi)
    rs75 = (2.0 * kb75 * rho_h) / (kb75 + 1.0)
    tau_psi = (rs30**2 - 1.0) / ((rs30 * rho_s - 1.0) + rs75 * (rs30 - rho_s))
    lai_sp = 0.2
    e1 = math.exp(-math.sqrt(zeta) * kb30 * lai_sp)
    t_ok = ((rs30**2 - 1.0) * e1) / ((rs30 * rho_s - 1.0) + rs30 * (rs30 - rho_s) * math.exp(-2.0 * math.sqrt(zeta) * kb30 * lai_sp))
    t_a1 = ((rs30**2 - 1.0) * e1) / ((rs30 * rho_s - 1.0) + rs30 * (rs30 - rho_s) * math.exp(-2.0 * math.sqrt(zeta * kb30 * lai_sp)))
    print(f"  Eq.(A1): psi=75/thetaS=30 LAI=0 tau={tau_psi:.5f}; LAI=0.2 exp_ratio={math.sqrt(zeta*kb30*lai_sp)/(math.sqrt(zeta)*kb30*lai_sp):.2f}x (true={t_ok:.5f}, A1={t_a1:.5f})")

    print("\n=== [2] Table 4 vs Table 11 (Cm) & Controls ===")
    traits = [
        ("Cab", 0, 110, 8.480), ("Car", 0, 30, 4.477), ("Cw", 0, 0.0525, 0.008),
        ("Ant", 0, 40, 4.617), ("Cbrown", 0, 2, 0.232), ("LAI", 0, 8, 0.592),
        ("Leaf Angle", 20, 80, 6.436),
    ]
    for name, lo, hi, rmse in traits:
        print(f"  {name:10s}: W={hi-lo:8.4f}, RMSE={rmse:6.3f}, RMSE/W={rmse/(hi-lo):.4f}")
    w_pub = 0.0031 - 0.0017
    pop_ceil = math.sqrt(0.0005**2 + (w_pub / 2) ** 2)
    print(f"  Cm pub [0.0017,0.0031]: W={w_pub:.4f}, Pop+r ceil={pop_ceil:.6f}, RMSE_min=0.0035 ({0.0035/w_pub:.2f}x W, {0.0035/pop_ceil:.2f}x ceil)")
    w_code = 0.0331 - 0.0017
    print(f"  Cm code [0.0017,0.0331]: W={w_code:.4f}, RMSE/W={0.004/w_code:.4f}")

    print("\n=== [3] Eq. (19)-(20) fIPAR ===")
    glai, fapar, k = 1.5, 0.45, 0.5
    lai = glai
    hist = []
    for _ in range(6):
        fipar = 1.0 - math.exp(k * lai)
        fg = fapar / fipar
        lai = glai / fg
        hist.append(round(lai, 4))
    print(f"  Literal Eq.(20) LAI steps: {hist}")
    lai_c = glai
    for _ in range(80):
        fg_c = fapar / (1.0 - math.exp(-k * lai_c))
        lai_c = glai / fg_c
    print(f"  Corrected Beer-Lambert: fg*={fg_c:.6f}, LAI*={lai_c:.6f}, res={abs(fapar - fg_c*(1-math.exp(-k*lai_c))):.2e}")

    print("\n=== [4] Units & Singularities ===")
    lv_c = (2.501 - 0.00237 * 20.0) * 1e6
    lv_k = (2.501 - 0.00237 * 293.15) * 1e6
    conv = lv_c / 86400.0
    e_wm2 = 80.0
    e_mm = e_wm2 / conv
    i_mm = 0.2 * 2.0 * (1.0 - 1.0 / (1.0 + (0.7 * 10.0) / (0.2 * 2.0)))
    print(f"  ETLook conv={conv:.2f} W m^-2/(mm d^-1); lit={e_wm2+i_mm:.4f} vs true={e_mm+i_mm:.4f} ({(e_wm2+i_mm)/(e_mm+i_mm):.2f}x)")
    et_c, et_k = 86400 * 100 / lv_c, 86400 * 100 / lv_k
    print(f"  Eq.(17)-(18) LE=100: lv_C={lv_c:.0f}, lv_K={lv_k:.0f} ({100*(lv_k-lv_c)/lv_c:+.2f}%), ET_C={et_c:.4f}, ET_K={et_k:.4f} ({100*(et_k-et_c)/et_c:+.2f}%)")
    p0_4, p0_6 = math.exp(-2.0), math.exp(-3.0)
    print(f"  Eq.(15): PAR={(0.08-(1-p0_4)*0.12)/p0_4:+.4f}, NIR={(0.48-(1-p0_6)*0.42)/p0_6:+.4f}")

    print("\n=== [5] Cross-table Checks ===")
    print(f"  FR-Lam dist={haversine_km(43.4964, 1.2378, 47.322918, 2.284102):.2f} km")
    print(f"  ES-Agu dist={haversine_km(36.9393, -2.0340, 39.680984, -1.8424112):.2f} km")
    t10 = [("Ensemble", "0.87", "0.47"), ("TSEB-PT", "0.97", "0.53"), ("ETLook", "0.98", "0.53"), ("WaPOR ET", "1.00", "0.58")]
    ivs = {}
    for name, r_s, rr_s in t10:
        lo, hi = half_ulp_ratio(r_s, rr_s, 2, 2)
        ivs[name] = (lo, hi)
        print(f"  Table 10 {name:8s}: [{lo:.4f}, {hi:.4f}]")
    gap = min(ivs[k][0] for k in ("Ensemble", "TSEB-PT", "ETLook")) - ivs["WaPOR ET"][1]
    print(f"  Table 10 strict gap = {gap:.4f} mm/d")
    b_nt = (13088 * Fraction("0.07") - 10819 * Fraction("0.03")) / (13088 - 10819)
    b_ne = (13077 * Fraction("-0.05") - 10804 * Fraction("-0.05")) / (13077 - 10804)
    b_ns = (13073 * Fraction("0.01") - 10804 * Fraction("-0.01")) / (13073 - 10804)
    print(f"  Non-EBC implied Bias: TSEB={float(b_nt):+.4f}, ETLook={float(b_ne):+.4f}, Ens={float(b_ns):+.4f}")
    t5 = {
        "S3A SW":  ["0.10","-0.18","0.23","0.09","0.08","0.03","0.13","-0.41","0.32","0.04","0.09","0.01","0.21","-0.13","0.19","0.12","0.02"],
        "S3A PAR": ["0.10","0.14","-0.01","0.24","0.17","0.24","0.15","-0.26","0.21","0","0","0","0","0","0","0","0"],
        "S3A NIR": ["0","0","0","0","0","0","0","0","0","0.04","0.17","0","0.55","-0.39","0.40","0.19","0.07"],
        "S3B SW":  ["0.10","-0.18","0.23","0.09","0.08","0.03","0.14","-0.42","0.32","0.04","0.09","0.01","0.21","-0.13","0.19","0.12","0.02"],
        "S3B PAR": ["0.10","0.14","-0.01","0.25","0.17","0.24","0.16","-0.28","0.21","0","0","0","0","0","0","0","0"],
        "S3B NIR": ["0","0","0","0","0","0","0","0","0","0.04","0.17","0","0.55","-0.38","0.40","0.19","0.07"],
    }
    print("  Table 5 sums:", {k: float(sum(Fraction(x) for x in v)) for k, v in t5.items()})
    r_err = (4 * 0.87**2 - 0.97**2 - 0.98**2) / (2 * 0.97 * 0.98)
    print(f"  Table 8 r_err={r_err:.3f}; Table 9 implied LE={127/0.67:.1f}, H={165/0.61:.1f}, Bias(H+LE)={-2-85}")
    # Table 12 vs Table C2 10-AOI means
    c2 = {
        "TsHARP": [0.76,0.61,1.24,0.73,0.86,0.67,0.93,0.76,1.13,0.84],
        "DMS-Ref": [0.71,0.58,0.94,0.60,0.80,0.63,0.86,0.64,1.01,0.71],
        "DMS-WaPOR": [0.72,0.59,0.96,0.63,0.82,0.63,0.87,0.64,1.01,0.72],
        "DMS-WaPOR-sel": [0.72,0.59,0.96,0.61,0.80,0.63,0.85,0.64,1.00,0.71],
    }
    print("  Table C2 RMSE 10-AOI means:", {k: round(sum(v)/len(v), 3) for k, v in c2.items()})


if __name__ == "__main__":
    main()
