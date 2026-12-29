"""Independent verification script for pool/legacy-d12837429092
(BRIE v1.0, Nienhuis & Lorenzo-Trueba, GMD 12, 4013-4030, 2019).

Single-threaded, stdlib-only, low memory (<50 MB), fast (<10 s).
Does NOT execute any author MATLAB code.
"""

import cmath
from fractions import Fraction
import math
import pathlib
import re

SCRATCH = pathlib.Path(".")


def dump_xml_checks():
    gmd = (SCRATCH / "gmd_brie.xml").read_text("utf-8")
    print("=== 0. GMD XML EQUATIONS & TABLE 1 CHECK ===")
    want = {
        "Ch1.E14", "Ch1.E17", "Ch1.E20", "Ch1.E21", "Ch1.E22",
        "Ch1.E25", "Ch1.E31", "Ch1.E34", "Ch1.E37", "Ch1.E39",
        "Ch1.E41", "Ch1.E47",
    }
    for m in re.finditer(r'<disp-formula[^>]*id="([^"]+)"[^>]*>(.*?)</disp-formula>', gmd, re.S):
        fid = m.group(1)
        if fid in want:
            txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(2))).strip()
            print(f"  [{fid}] {txt[:260]}")
    # Check Table 1 units for Q_{s,in}, Q_{overwash}, Q_{inlet} and x_s, x_b refs
    t1 = re.search(r'<table-wrap[^>]*id="Ch1.T1"[^>]*>(.*?)</table-wrap>', gmd, re.S)
    if t1:
        for row in re.findall(r"<row[^>]*>(.*?)</row>", t1.group(1), re.S):
            rtxt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", row)).strip()
            if any(k in rtxt for k in ("Q s,in", "overwash", "Q inlet", "Aspect ratio", "Grain size", "Shoreline position", "Back-barrier")):
                print(f"  [T1] {rtxt[:200]}")


def inlet_fracs(I_val):
    x = I_val ** 3
    beta = 1.0 / (1.0 + 10.0 * x)
    beta_r = 1.0 / (1.0 + 0.9 / x)
    delta = 1.0 / (1.0 + 3.0 / x)
    alpha = 1.0 - beta - delta
    alpha_r = 0.6 * alpha
    return alpha, alpha_r, beta, beta_r, delta


def solve_cardano(ah, gam, uet):
    rad = (
        ah**3 * gam**-2 * uet**2
        - ah**4 * uet**-2
        + 2.0 * ah**2 * uet**-4
        - 9.0 * ah * gam**-2
        - uet**-6
        + 6.75 * gam**-4 * uet**4
    )
    inner = 6.0 * math.sqrt(3.0) * cmath.sqrt(rad) - 27.0 * gam**-2 * uet**2 - 2.0 * ah**3 + 18.0 * ah * uet**-2
    f0 = inner ** (1.0 / 3.0)
    at = 2.0 * ah / 3.0 + (2.0 ** (2.0 / 3.0)) * f0 / 6.0 + (2.0 ** (1.0 / 3.0)) * (3.0 + ah**2 * uet**2) / (3.0 * uet**2 * f0)
    return rad, at


def main():
    dump_xml_checks()
    g = 9.81
    sec_yr = 3600 * 24 * 365

    print("\n=== 1. Baseline: Eqs. (1)-(4), Eq. (12)->(13), Cardano (18)-(19) ===")
    H_b, D_T_b, D_lag, W_b, f_fine = 2.0, 10.0, 3.0, 200.0, 0.25
    Q_ow_b, Q_ow_h, Q_sf = 12.0, 8.0, 5.0
    dxt = 4.0 * Q_sf * (H_b + D_T_b) / (D_T_b * (2.0 * H_b + D_T_b))
    dxs_ow = 2.0 * (Q_ow_b + Q_ow_h) / ((2.0 * H_b + D_T_b) * (1.0 - f_fine))
    dxs_sf = -4.0 * Q_sf * (H_b + D_T_b) / ((2.0 * H_b + D_T_b) ** 2)
    dxb = Q_ow_b / (H_b + D_lag)
    dH = Q_ow_h / W_b
    sf_res = 0.5 * D_T_b * dxt + (0.5 * D_T_b + H_b) * dxs_sf
    ow_e = (1.0 - f_fine) * (0.5 * D_T_b + H_b) * dxs_ow
    ow_d = W_b * dH + (H_b + D_lag) * dxb
    print(f"  sf_res={sf_res:.3e} ow_e={ow_e:.6f} ow_d={ow_d:.6f}")

    # Eq. (12) quadrature vs Eq. (13)
    e_s, c_s, R_s, Hs, Tp, D50 = 0.01, 0.01, 1.65, 1.0, 10.0, 1e-4
    ws = R_s * g * D50**2 / (18e-6 + math.sqrt(0.75 * R_s * g * D50**3))
    DT = 0.018 * Hs * Tp * math.sqrt(g / (R_s * D50))
    z0 = Hs / 0.4
    phi = 16.0 * e_s * c_s / (15.0 * math.pi * R_s * g)
    n = 10000
    dz = (DT - z0) / n
    integ = 0.0
    for i in range(n):
        zm = z0 + (i + 0.5) * dz
        Hz = Hs * math.sqrt((math.sqrt(g) * Tp / (4.0 * math.pi)) / math.sqrt(zm))
        integ += phi * (Hz**5) * (g**2.5) / (32.0 * ws**2 * zm**2.5) * dz
    ksf_12 = sec_yr * integ / (DT - z0)
    ksf_13 = sec_yr * (e_s * c_s * g**(11/4) * Hs**5 * Tp**(5/2)) / (960.0 * R_s * math.pi**(7/2) * ws**2) * (1.0 / (2.75 * z0**2.75) - 1.0 / (2.75 * DT**2.75)) / (DT - z0)
    print(f"  Eq12={ksf_12:.2f} Eq13={ksf_13:.2f} ratio={ksf_13/ksf_12:.8f}")

    print("\n=== 2. Defect 1: Eqs. (20)-(22) ===")
    a0, omega, f_marsh = 0.5, 1.4e-4, 0.5
    L_lag, W_lag, W_bar, D_lag_in, n_man, u_e = 10000.0, 5000.0, 200.0, 3.0, 0.05, 1.0
    A_basin = (1.0 - f_marsh) * L_lag * W_lag
    c_d = g * n_man**2 / (D_lag_in ** (1.0 / 3.0))
    A_star = omega * A_basin * math.sqrt(a0 / g)
    U_star = math.sqrt(g * a0)
    A_H_t = omega * W_bar / U_star
    u_e_t = u_e / U_star
    ga = 0.01
    gam_true = math.sqrt(ga) * math.sqrt(A_star) / ((8.0 / (3.0 * math.pi)) * c_d * W_bar)
    gam_20 = ga * math.sqrt(A_star) / ((8.0 / (3.0 * math.pi)) * c_d * W_bar)
    A_crit = (4.0 * A_H_t + math.sqrt(16.0 * A_H_t**2 - 12.0 * (A_H_t**2 - 1.0 / u_e_t**2))) / 6.0
    f_max = A_crit - (u_e_t**2) * A_crit * (A_crit - A_H_t)**2
    gam_min = (u_e_t**2) / math.sqrt(f_max)
    rad, At_c = solve_cardano(A_H_t, gam_true, u_e_t)
    At = At_c.real
    cubic_res = u_e_t**2 * At * (At - A_H_t)**2 - At + u_e_t**4 / gam_true**2
    A_eq = A_star * At
    D_eq = math.sqrt(ga * A_eq)
    xi = gam_true * math.sqrt(At) * (At - A_H_t)**2
    u_eq = math.sqrt((g * a0 / 2.0) * gam_true * math.sqrt(At) * (-xi + math.sqrt(xi**2 + 4.0)))
    lhs = ((g * A_eq / (omega * A_basin) - omega * W_bar) * u_eq)**2 + ((8.0 / (3.0 * math.pi)) * (c_d * W_bar / D_eq) * u_eq**2)**2
    rhs = (g * a0)**2
    xi20 = gam_20 * math.sqrt(A_crit) * (A_crit - A_H_t)**2
    u_pk20 = U_star * math.sqrt((gam_20 / 2.0) * math.sqrt(A_crit) * (-xi20 + math.sqrt(xi20**2 + 4.0)))
    A_21 = omega * A_basin * math.sqrt(g * a0) * At
    u_22 = math.sqrt((a0 / (2.0 * g)) * gam_true * math.sqrt(At) * (-xi + math.sqrt(xi**2 + 4.0)))
    print(f"  gam_true={gam_true:.6f} gam_min={gam_min:.6f} gam_20={gam_20:.6f} u_pk20={u_pk20:.4f}")
    print(f"  Cardano rad={rad:.4f} Im(At)={At_c.imag:.2e} cubic_res={cubic_res:.2e} helm_rel={abs(lhs-rhs)/rhs:.2e}")
    print(f"  A_eq={A_eq:.2f} A_21={A_21:.2f} ratio={A_21/A_eq:.6f}")
    print(f"  u_eq={u_eq:.6f} u_22={u_22:.6f} ratio={u_eq/u_22:.6f}")

    print("\n=== 3. Defect 2: Eq. (34) ===")
    for Iv in (1e-3, 0.2, 0.5):
        _, _, be, ber, _ = inlet_fracs(Iv)
        print(f"  I={Iv}: beta+beta_r={be+ber:.6f} sink={1-be-ber:.6f} ratio={(be+ber)/(1-be-ber):.4f}x")
    print(f"  exact 5729/400 = {5729/400:.4f}")
    _, _, be05, ber05, _ = inlet_fracs(0.5)
    print(f"  Qs=-1e5, I=0.5: dx_s/dt = {((be05+ber05)*(-1e5))/((2+10)*500):+.4f} m/yr")

    print("\n=== 4. Defect 3: Eq. (31) & barrier_model.m:245/247 ===")
    for r in (Fraction(3, 4), Fraction(3, 2)):
        vr = (1 + Fraction(3, 5) / r) / Fraction(8, 5)
        print(f"  r={r}: v_dn/v_up = {vr} ({float(vr):.4f})")
    lo, hi = 1.0, 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        al, _, _, ber, _ = inlet_fracs(mid)
        if al - ber > 0:
            lo = mid
        else:
            hi = mid
    I_star = 0.5 * (lo + hi)
    al2, _, _, ber2, de2 = inlet_fracs(2.0)
    print(f"  I_*={I_star:.6f}, unif delta_r(I=2)={al2-ber2:+.4f}, r=0.5 delta+delta_r={de2+0.5*al2-ber2:+.6f}")

    print("\n=== 5. Defect 4: Eq. (39), (37) vs (41) ===")
    for a, h in ((Fraction(4, 5), Fraction(1, 5)), (Fraction(1, 2), Fraction(1, 5)), (Fraction(0, 1), Fraction(1, 5))):
        s39 = 2 - h + a * h
        rat = (2 - 3 * h + a * h) / (1 - 2 * h)
        print(f"  a={float(a)}, h={float(h)}: sum={s39} ({float(s39):.2f}), D_ratio={rat} ({float(rat):.4f})")
    a_h, h_h = Fraction(4, 5), Fraction(3, 5)
    print(f"  sign flip (0.8, 0.6): true={1-2*h_h}, eq39={2-3*h_h+a_h*h_h}")
    q = (4.0 / math.pi) * (2.0 ** (-1.1))
    Ds = (0.06 / (2.0 + 8.9)) * (1.0**2.4) * (10.0**0.2) * (q * 0.6)
    bp = (Ds * 0.05 / 2.0) / (100.0**2)
    bc = (Ds * sec_yr * 0.05 / 2.0) / (100.0**2)
    print(f"  beta_printed={bp:.3e} beta_correct={bc:.4f} factor={bc/bp:.0f}")

    print("\n=== 6. Defect 5: Eq. (47) breach flux ===")
    Wb, Win, Dlag, H, Din, dt = 200.0, 500.0, 3.0, 2.0, 4.0, 0.05
    dxb_b = Wb * (H + Din) / Dlag
    q47 = (dxb_b / dt) * ((H + Din) / Wb)
    qtrue = (dxb_b / dt) * Dlag * Win
    qcode = ((H + Dlag) * Wb * Win) / dt
    print(f"  q47={q47:.1f} qtrue={qtrue:.1f} (ratio={qtrue/q47:.0f}x) qcode={qcode:.1f} (ratio={qtrue/qcode:.2f}x)")

    print("\n=== 7. Defect 6: Shoreface paper vs code ===")
    def sf(d50, dt_ov, z0v):
        ws_ = R_s * g * d50**2 / (18e-6 + math.sqrt(0.75 * R_s * g * d50**3))
        dt_ = dt_ov if dt_ov is not None else 0.018 * Hs * Tp * math.sqrt(g / (R_s * d50))
        s_ = (3.0 * ws_ / (4.0 * math.sqrt(g * dt_))) * (5.0 + 3.0 * Tp**2 * g / (4.0 * math.pi**2 * dt_))
        k_ = sec_yr * (e_s * c_s * g**(11/4) * Hs**5 * Tp**(5/2)) / (960.0 * R_s * math.pi**(7/2) * ws_**2) * (4.0/11.0 * (z0v**(-11/4) - dt_**(-11/4))) / (dt_ - z0v)
        return ws_, dt_, s_, k_
    wp, dp, sp, kp = sf(1e-4, None, Hs / 0.4)
    wc, dc, sc, kc = sf(2e-4, 8.9 * Hs, 2.0 * Hs / 0.78)
    print(f"  Paper: ws={wp:.6f} DT={dp:.3f} s={sp:.6f} k={kp:.2f}")
    print(f"  Code : ws={wc:.6f} DT={dc:.3f} s={sc:.6f} k={kc:.2f}")
    print(f"  Ratio: ws={wc/wp:.3f}x DT={dc/dp:.3f}x s={sc/sp:.3f}x k={kc/kp:.3f}x")


if __name__ == "__main__":
    main()

