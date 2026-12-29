"""Independent verification of legacy-8100ad84c01e (arXiv:2508.06341v2 Tables 1-2).

Pure Python standard library; single-threaded; no author scripts executed.
Checks: binary parameters, geometric/physical units, Kerr horizon/ISCO formulas
(both prograde and retrograde branches), linear regressions, single-point and
two-endpoint SpinEffectSeparable contract screening, rounding/ratio/typo checks,
and neutrino/resolution sensitivity comparisons.
"""
from fractions import Fraction
import math

# CODATA 2018 / IAU nominal constants (SI)
G = 6.67430e-11          # m^3 kg^-1 s^-2
C = 299792458.0          # m s^-1
M_SUN = 1.98847e30       # kg

def L_g(m_msun: float) -> float:
    return G * m_msun * M_SUN / (C * C)

def T_g(m_msun: float) -> float:
    return G * m_msun * M_SUN / (C ** 3)

def r_isco_over_M(a_signed: float) -> float:
    """Bardeen-Press-Teukolsky ISCO radius in units of GM/c^2.
    a_signed > 0 for prograde, a_signed < 0 for retrograde.
    """
    a = abs(a_signed)
    z1 = 1.0 + (1.0 - a * a) ** (1.0 / 3.0) * (
        (1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0)
    )
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    sgn = 1.0 if a_signed >= 0.0 else -1.0
    return 3.0 + z2 - sgn * math.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))

def ols(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    slope = sxy / sxx
    intercept = my - slope * mx
    r2 = (sxy * sxy) / (sxx * syy)
    rss = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    se_slope = math.sqrt((rss / (n - 2)) / sxx)
    return slope, intercept, r2, se_slope, sxx

def spin_effect_separable(hr: dict, mr: dict, left: int, right: int, same_setup: bool) -> str:
    if not same_setup or any(row.get(k) is None for row in (hr, mr) for k in (left, right)):
        return "undetermined"
    bound = max(abs(hr[k] - mr[k]) for k in (left, right))
    return "above" if abs(hr[right] - hr[left]) > bound else "not_above"

def main():
    print("=== [1] Binary parameters ===")
    M_BH, M_NS = Fraction(36, 10), Fraction(14, 10)
    Q_exact = M_BH / M_NS
    eta_exact = (M_BH * M_NS) / (M_BH + M_NS) ** 2
    assert eta_exact == Q_exact / (1 + Q_exact) ** 2
    m_chirp = (float(M_BH * M_NS)) ** 0.6 / (float(M_BH + M_NS)) ** 0.2
    print(f"Q = {Q_exact} = {float(Q_exact):.6f} (label Q2.6 rounds 2.5714)")
    print(f"eta = {eta_exact} = {float(eta_exact):.6f}")
    print(f"M_chirp = {m_chirp:.5f} Msun (paper reports 1.91 Msun)")

    print("\n=== [2] Geometric/physical units & Kerr quantities ===")
    L_bh = L_g(float(M_BH))
    T_tot = T_g(float(M_BH + M_NS))
    print(f"GM_BH/c^2 = {L_bh/1e3:.4f} km; G*M_tot/c^3 = {T_tot*1e6:.3f} us")
    print(f"7 ms = {7e-3/T_tot:.2f} M_tot; 13 ms = {13e-3/T_tot:.2f} M_tot")
    print(f"dx=221 m = {221.0/L_bh:.4f} M_BH; dx=346 m = {346.0/L_bh:.4f} M_BH")
    print(f"4.5 km = {4500.0/L_bh:.4f} M_BH; 2M={2*L_bh/1e3:.3f} km; M/2={0.5*L_bh/1e3:.3f} km")
    for a_i in range(9):
        a = a_i / 10.0
        rp = 1.0 + math.sqrt(1.0 - a * a)
        mirr_frac = math.sqrt(rp / 2.0)
        mirr = mirr_frac * float(M_BH)
        r_area = 2.0 * mirr * L_g(1.0) / 1e3
        ri = r_isco_over_M(a)
        print(f"a={a:.1f}: r+/M={rp:.4f} ({rp*L_bh/1e3:.3f} km) Mirr={mirr:.4f} Msun (Mirr/M={mirr_frac:.4f}) R_area={r_area:.3f} km r_ISCO/M={ri:.4f} ({ri*L_bh/1e3:.3f} km)")
    print(f"ISCO branch checks: prograde(+1)={r_isco_over_M(1.0):.6f}, (0)={r_isco_over_M(0.0):.6f}, retrograde(-1)={r_isco_over_M(-1.0):.6f}")
    # Also note what happens if the prograde sign is mistakenly applied at a=-1:
    print(f"Note: prograde formula evaluated at a=-1 gives {3+math.sqrt(3+1)-(math.sqrt(4*2*0) if False else math.sqrt((3-1)*(3+1+2*2))):.6f} (wrong branch; true retrograde ISCO is 9.000000)")

    rho_unit_cgs = (M_SUN / (L_g(1.0) ** 3)) * 1e-3  # kg/m^3 -> g/cm^3
    print(f"\n=== [3] Density unit ===")
    print(f"rho_unit (G=c=Msun=1) = {rho_unit_cgs:.4e} g/cm^3")
    print(f"6.2e6 g/cm^3 = {6.2e6/rho_unit_cgs:.4e} code; 1e11 g/cm^3 = {1e11/rho_unit_cgs:.4e} code")

    # Table 1 HR values transcribed directly from arXiv:2508.06341v2 HTML
    spins = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
    data = {
        "Mej":   [Fraction("0.020"), Fraction("0.056"), Fraction("0.047"), Fraction("0.120"), Fraction("0.296"), Fraction("0.589"), Fraction("1.230"), Fraction("2.050"), Fraction("0.780")],  # 1e-2 Msun
        "Mfast": [Fraction("1.570"), Fraction("0.047"), Fraction("0.280"), Fraction("1.190"), Fraction("2.250"), Fraction("1.290"), Fraction("9.070"), Fraction("26.150"), Fraction("88.630")], # 1e-5 Msun
        "Mfb":   [Fraction("0.110"), Fraction("0.250"), Fraction("0.290"), Fraction("0.560"), Fraction("1.050"), Fraction("1.730"), Fraction("2.690"), Fraction("3.690"), Fraction("1.610")],  # 1e-2 Msun
        "Mdisk": [Fraction("0.028"), Fraction("0.056"), Fraction("0.061"), Fraction("0.104"), Fraction("0.129"), Fraction("0.151"), Fraction("0.110"), Fraction("0.143"), Fraction("0.153")],  # Msun
        "Msp1":  [Fraction("0.021"), Fraction("0.029"), Fraction("0.104"), Fraction("0.152"), Fraction("0.102"), Fraction("0.276"), Fraction("0.556"), Fraction("1.652"), Fraction("2.373")],  # 1e-2 Msun
        "Msp2":  [Fraction("0.42"),  Fraction("1.00"),  Fraction("1.82"),  Fraction("2.46"),  Fraction("5.80"),  Fraction("12.20"), Fraction("29.10"), Fraction("47.40"), Fraction("72.30")],  # 1e-4 Msun
    }
    mr0 = {
        "Mej": Fraction("0.029"), "Mfast": Fraction("0.544"), "Mfb": Fraction("0.135"),
        "Mdisk": Fraction("0.027"), "Msp1": Fraction("0.015"), "Msp2": Fraction("0.69"),
    }
    lr0 = {
        "Mej": Fraction("0.039"), "Mfast": Fraction("0.286"), "Mfb": Fraction("0.142"),
        "Mdisk": Fraction("0.025"), "Msp1": Fraction("0.017"), "Msp2": Fraction("0.77"),
    }
    nn0 = {
        "Mej": Fraction("0.019"), "Mfast": Fraction("0.612"), "Mfb": Fraction("0.110"),
        "Mdisk": Fraction("0.028"), "Msp1": Fraction("0.013"), "Msp2": Fraction("3.31"),
    }
    mr08 = {
        "Mej": Fraction("5.186"), "Mfast": Fraction("22.60"), "Mfb": Fraction("1.204"),
        "Mdisk": Fraction("0.103"), "Msp1": None, "Msp2": None,
    }
    nn08 = {
        "Mej": Fraction("3.38"), "Mfast": Fraction("27.700"), "Mfb": Fraction("3.801"),
        "Mdisk": Fraction("0.226"), "Msp1": Fraction("2.863"), "Msp2": Fraction("194.70"),
    }

    print("\n=== [4] Linear regressions (a=0..0.5 and a=0.1..0.5) & monotonicity ===")
    for k in ("Mej", "Mfast", "Mfb", "Mdisk", "Msp1", "Msp2"):
        vals_f = [float(v) for v in data[k]]
        sl, ic, r2, se, sxx = ols(spins[:6], vals_f[:6])
        print(f"{k:5s} a=0..0.5: slope={sl:.5f}, R2={r2:.6f} (trunc2={math.floor(r2*100)/100:.2f}, round2={r2:.2f}, round3={r2:.3f}), se_slope={se:.5f}, slope/se={sl/se:.4f}")
        if k == "Mfast":
            sig = abs(float(data[k][0] - mr0[k]))
            sig_b = sig / math.sqrt(sxx)
            print(f"      a=0..0.5 hypothetic sigma=|HR-MR|={sig:.3f}: sigma_b={sig_b:.4f}, slope/sigma_b={sl/sig_b:.4f}")
            sl2, _, r22, se2, _ = ols(spins[1:6], vals_f[1:6])
            print(f"      a=0.1..0.5: slope={sl2:.5f}, R2={r22:.6f}, se_slope={se2:.5f}, slope/se={sl2/se2:.4f}")
        nonmono = [f"{spins[i]}->{spins[i+1]}" for i in range(8) if data[k][i + 1] < data[k][i]]
        print(f"      non-monotone steps: {nonmono}")

    print("\n=== [5] Exact signed diffs & single-point a=0 |HR-MR| comparison ===")
    mfast_diffs = [data["Mfast"][i + 1] - data["Mfast"][i] for i in range(5)]
    print(f"Mfast signed steps (1e-5 Msun): {[float(d) for d in mfast_diffs]}")
    for k in ("Mej", "Mfast", "Mfb", "Mdisk", "Msp1", "Msp2"):
        d_res = abs(data[k][0] - mr0[k])
        rel = float(d_res / data[k][0])
        spread = float(max(data[k][0], mr0[k], lr0[k]) - min(data[k][0], mr0[k], lr0[k]))
        steps = [abs(data[k][i + 1] - data[k][i]) for i in range(5)]
        le = sum(1 for s in steps if s <= d_res)
        eq_ties = [f"{spins[i]}->{spins[i+1]}" for i, s in enumerate(steps) if s == d_res]
        print(f"{k:5s}: |HR-MR|={float(d_res):.3f} (rel={rel:.4f}, max-min={spread:.3f}), steps={[float(s) for s in steps]}, <=: {le}/5, exact ties: {eq_ties}")
    print(f"Exact Mfast cumulative: a=0.1->0.5 = {float(data['Mfast'][5]-data['Mfast'][1]):.3f} (>{float(abs(data['Mfast'][0]-mr0['Mfast'])):.3f}: {data['Mfast'][5]-data['Mfast'][1] > abs(data['Mfast'][0]-mr0['Mfast'])}), a=0->0.5 = {float(data['Mfast'][5]-data['Mfast'][0]):.3f}")

    print("\n=== [6] Two-endpoint SpinEffectSeparable contract ===")
    fast_int = {i: int(data["Mfast"][i] * 1000) for i in range(9)}
    mr_fast_int = {0: 544, 8: 22600}
    for l, r in [(i, i + 1) for i in range(5)] + [(1, 5), (0, 5)]:
        res = spin_effect_separable(fast_int, mr_fast_int, l, r, True)
        assert res == "undetermined"
    print("Mfast (5 adj steps + 1->5 + 0->5): all undetermined")
    ej_hr_int = {0: 20, 8: 780}
    ej_mr_int = {0: 29, 8: 5186}
    ej_08 = spin_effect_separable(ej_hr_int, ej_mr_int, 0, 8, True)
    print(f"Mej(0->0.8): {ej_08} (|HR diff|={abs(780-20)/1000:.3f}, bound={max(abs(20-29), abs(780-5186))/1000:.3f} [1e-2 Msun])")
    # Control checks: synthetic strictly separated & setup mismatch
    assert spin_effect_separable({0: 20, 8: 780}, {0: 29, 8: 775}, 0, 8, True) == "above"
    assert spin_effect_separable({0: 20, 8: 780}, {0: 29, 8: 775}, 0, 8, False) == "undetermined"
    print("Contract controls (synthetic above, same_setup=False -> undetermined): PASS")

    print("\n=== [7] a=0.8 & a=0 resolution/neutrino sensitivity ===")
    for k in ("Mej", "Mfast", "Mfb", "Mdisk"):
        hr, mr, nn = data[k][8], mr08[k], nn08[k]
        print(f"a=0.8 {k:5s}: MR/HR={float(mr/hr):.4f}, |HR-MR|/HR={float(abs(hr-mr)/hr):.4f}, NN/HR={float(nn/hr):.4f}, (NN-HR)/HR={float((nn-hr)/hr):.4f}")
    print(f"a=0 NN comparisons: Mfast HR/NN={float(data['Mfast'][0]/nn0['Mfast']):.4f}, Msp2 NN/HR={float(nn0['Msp2']/data['Msp2'][0]):.4f}, Mej HR/NN={float(data['Mej'][0]/nn0['Mej']):.4f}, Msp1 HR/NN={float(data['Msp1'][0]/nn0['Msp1']):.4f}")
    print(f"Cross-res ratio: a=0.8 MR Mej / a=0.7 HR Mej = {float(mr08['Mej']/data['Mej'][7]):.4f}")

    print("\n=== [8] Preprint text vs Table 1 numeric checks ===")
    print(f"Msp1 a07/a01 = {float(data['Msp1'][7]/data['Msp1'][1]):.4f}; a07/a04 = {float(data['Msp1'][7]/data['Msp1'][4]):.4f}")
    print(f"Msp2 a07/a01 = {float(data['Msp2'][7]/data['Msp2'][1]):.4f}; a07/a04 = {float(data['Msp2'][7]/data['Msp2'][4]):.4f}")
    print(f"Msp1 excl a08 [Msun]: min={float(min(data['Msp1'][:8])*Fraction('1e-2')):.3e}, max={float(max(data['Msp1'][:8])*Fraction('1e-2')):.3e}")
    print(f"Msp2 excl a08 [Msun]: min={float(min(data['Msp2'][:8])*Fraction('1e-4')):.3e}, max={float(max(data['Msp2'][:8])*Fraction('1e-4')):.3e}")
    sp1_max = data["Msp1"][7] * Fraction("1e-2")
    sp2_max = data["Msp2"][7] * Fraction("1e-4")
    sp1_min = data["Msp1"][0] * Fraction("1e-2")
    sp2_min = data["Msp2"][0] * Fraction("1e-4")
    print(f"Msp1/Msp2 at max (a=0.7) = {float(sp1_max/sp2_max):.4f}; at min (a=0, table) = {float(sp1_min/sp2_min):.4f}")
    print(f"Text lower bound ratio 2.1e-3 / 4.21e-5 = {2.1e-3/4.21e-5:.3f}; table 2.1e-4 / 4.21e-5 = {2.1e-4/4.21e-5:.3f}")
    print(f"4.21e-5 vs table 0.42e-4 rel diff = {abs(4.21e-5-4.2e-5)/4.2e-5:.4f}")
    print(f"Msp2(a=0.8) = {float(data['Msp2'][8]*Fraction('1e-4')):.3e} Msun; Msp2(a=0.8 NN) = {float(nn08['Msp2']*Fraction('1e-4')):.3e} Msun")
    print(f"Mfast [Msun]: a07={float(data['Mfast'][7]*Fraction('1e-5')):.3e}, a08={float(data['Mfast'][8]*Fraction('1e-5')):.3e}, a08(NN)={float(nn08['Mfast']*Fraction('1e-5')):.3e}, a08(MR)={float(mr08['Mfast']*Fraction('1e-5')):.3e}")
    print(f"Roberts 0.08 / Q2.6a07 Mej 0.0205 = {0.08/float(data['Mej'][7]*Fraction('1e-2')):.4f}")

if __name__ == "__main__":
    main()
