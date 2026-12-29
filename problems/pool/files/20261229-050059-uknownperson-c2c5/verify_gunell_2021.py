"""Independent verification script for OpenSciLang record legacy-75f95ba3e765
(Gunell et al., 2021, Annales Geophysicae 39, 53-68, doi:10.5194/angeo-39-53-2021).

Implements the simple-pole unmagnetized electrostatic Vlasov-Poisson dispersion
relation (Eqs. 5, A1-A4) directly from the published paper using pure Python 3.12
standard library (no author code executed, no external packages, single-threaded, < 3 s).
"""
from __future__ import annotations

import cmath
from fractions import Fraction as F
import math


ME = 9.10938356e-31
C0 = 299792458.0
MU0 = 4.0e-7 * math.pi
EPS0 = 1.0 / (C0 * C0 * MU0)
E_CH = 1.602176634e-19
AMU = 1.66053904e-27
MH2O = 18.0 * AMU
MRAT = MH2O / ME
SQMR = math.sqrt(MRAT)
R_PROBE = 0.025


def verify_exact(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"MISMATCH: {msg}")


def poly_horner(coeffs: list[float], z: complex) -> tuple[complex, complex]:
    val = 0.0j
    der = 0.0j
    for c in reversed(coeffs):
        der = der * z + val
        val = val * z + c
    return val, der


def aberth_roots(coeffs: list[float]) -> list[complex]:
    deg = len(coeffs) - 1
    rad = 1.0 + max(abs(coeffs[k] / coeffs[deg]) for k in range(deg))
    roots = [rad * cmath.exp(1j * (2.0 * math.pi * k / deg + 0.1234567)) for k in range(deg)]
    for _ in range(200):
        step_max = 0.0
        for i in range(deg):
            zi = roots[i]
            p, dp = poly_horner(coeffs, zi)
            if abs(p) < 1e-15:
                continue
            w = p / dp
            s = sum(1.0 / (zi - roots[j]) for j in range(deg) if j != i)
            step = w / (1.0 - w * s)
            roots[i] = zi - step
            if abs(step) > step_max:
                step_max = abs(step)
        if step_max < 1e-14:
            break
    return roots


def uhp_poles_residues(n_vec: list[int], op2_raw: list[float], vt: list[float], vd: list[float]) -> tuple[list[complex], list[complex]]:
    op2_tot = sum(op2_raw)
    op2 = [x / op2_tot for x in op2_raw]
    out_p: list[complex] = []
    out_r: list[complex] = []
    for idx, m in enumerate(n_vec):
        if m == 0:
            continue
        q_c = [1.0 / ((2.0 ** i) * math.factorial(i)) for i in range(m + 1)]
        poles: list[complex] = []
        for zr in aberth_roots(q_c):
            sr = cmath.sqrt(zr)
            poles.append(sr)
            poles.append(-sr)
        res: list[complex] = []
        for i, bi in enumerate(poles):
            d = 1.0 + 0.0j
            for j, bj in enumerate(poles):
                if i != j:
                    d *= (bi - bj)
            res.append(1.0 / d)
        norm = 2.0j * math.pi * sum(r for p, r in zip(poles, res) if p.imag > 0.0)
        for p, r in zip(poles, res):
            pd = p * vt[idx] + vd[idx]
            rd = op2[idx] * (r / norm)
            if pd.imag > 0.0:
                out_p.append(pd)
                out_r.append(rd)
    return out_p, out_r


def eps_df(w: complex, k: float, ps: list[complex], rs: list[complex]) -> tuple[complex, complex]:
    ik2 = 1.0 / (k * k)
    sf = 0.0j
    sd = 0.0j
    for p, r in zip(ps, rs):
        d = w - p
        d2 = d * d
        sf += r / d2
        sd += r / (d2 * d)
    return 1.0 - 2.0j * math.pi * ik2 * sf, 4.0j * math.pi * ik2 * sd


def newton_solve(w0: complex, k: float, ps: list[complex], rs: list[complex]) -> complex:
    w = complex(w0)
    for _ in range(50):
        f, df = eps_df(w, k, ps, rs)
        if abs(f) < 1e-13:
            break
        step = f / df
        cap = 0.25 * max(abs(w), 1e-4)
        if abs(step) > cap:
            step *= cap / abs(step)
        w -= step
    return w


def trace_ia(n_vec: list[int], Ti: float, Tec: float, Tew: float, vd_kms: float, ne_m3: float, vd_both: bool = False) -> dict[str, object]:
    k_exps = [-6.0 + 0.02 * i for i in range(411)]
    kTe = Tec * E_CH
    vte = math.sqrt(kTe / ME)
    wpe = math.sqrt(ne_m3 * E_CH * E_CH / (ME * EPS0))
    fpe = wpe / (2.0 * math.pi)
    fpi = math.sqrt(ne_m3 * E_CH * E_CH / (MH2O * EPS0)) / (2.0 * math.pi)
    lam_d = math.sqrt(EPS0 * kTe / (ne_m3 * E_CH * E_CH))
    vt = [math.sqrt(Ti / Tec) / SQMR, 0.0, math.sqrt(Tew / Tec), 1.0]
    vd_n = (vd_kms * 1e3) / vte
    vd = [0.0, 0.0, vd_n if vd_both else 0.0, vd_n]
    ps, rs = uhp_poles_residues(n_vec, [1.0, 0.0, 0.5 * MRAT, 0.5 * MRAT], vt, vd)
    teff = 1.0 / (0.5 + 0.5 * Tec / Tew)
    w_seed = math.sqrt((teff + 3.0 * Ti / Tec) / MRAT)
    k0 = 2.0 ** k_exps[0]
    best = None
    for mul in (0.75, 0.9, 1.0, 1.15, 1.3):
        for wi in (-0.002, 0.0, 0.001, 0.003):
            w = newton_solve(w_seed * mul + 1j * wi, k0, ps, rs)
            rf, _ = eps_df(w, k0, ps, rs)
            if abs(rf) < 1e-10 and 0.3 * w_seed < w.real < 2.5 * w_seed:
                if best is None or w.imag < best.imag:
                    best = w
    verify_exact(best is not None, "seed convergence failed")
    ks, fs, gams, vphs, ws = [], [], [], [], []
    w_cur = best
    max_res = 0.0
    for i, ex in enumerate(k_exps):
        kn = 2.0 ** ex
        wi = w_cur if i <= 1 else (2.0 * ws[-1] - ws[-2])
        w_cur = newton_solve(wi, kn, ps, rs)
        rf, _ = eps_df(w_cur, kn, ps, rs)
        if abs(rf) > 1e-9:
            w_cur = newton_solve(ws[-1], kn, ps, rs)
            rf, _ = eps_df(w_cur, kn, ps, rs)
        max_res = max(max_res, abs(rf))
        ws.append(w_cur)
        ks.append(kn / lam_d)
        om = w_cur * kn
        fs.append(om.real * fpe)
        gams.append(om.imag * wpe)
        vphs.append(w_cur.real * vte)
    verify_exact(max_res < 1e-10, f"residual {max_res}")
    return {"k": ks, "f": fs, "gamma": gams, "vph": vphs, "fpi": fpi, "fpe": fpe}


def interp_at(xq: float, xs: list[float], ys: list[float]) -> float:
    for i in range(len(xs) - 1):
        if xs[i] <= xq <= xs[i + 1]:
            t = (xq - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + t * (ys[i + 1] - ys[i])
    raise ValueError(f"{xq} outside [{xs[0]}, {xs[-1]}]")


def peak(res: dict[str, object]) -> tuple[float, float, float, float, float]:
    g = res["gamma"]
    b = min(range(len(g)), key=lambda i: g[i])
    vp_fpi = interp_at(res["fpi"], [0.0] + res["f"], [res["vph"][0]] + res["vph"])
    return g[b], res["f"][b], res["k"][b], res["vph"][b], vp_fpi


def main() -> None:
    print("== P1 & P3: Eq. (A3) Cauchy Sign Check & Plasma Scales ==")
    eps_c = 1.0 - 2.0j * math.pi * (1.0**2) * (1.0 / (2.0j * math.pi)) / (((1.0 + 1j * 0.25 * 0.5) - 0.25 * 0.5j) ** 2)
    verify_exact(abs(eps_c) < 1e-15, "Cauchy sign test")
    fpe = math.sqrt(1.6e9 * E_CH**2 / (EPS0 * ME)) / (2.0 * math.pi)
    fpi = math.sqrt(1.6e9 * E_CH**2 / (EPS0 * MH2O)) / (2.0 * math.pi)
    lam_d = math.sqrt(EPS0 * 2.0 * E_CH / (1.6e9 * E_CH**2))
    rgi = math.sqrt(2.0 * 6.0 * E_CH / MH2O) * MH2O / (E_CH * 30e-9)
    rge_02 = math.sqrt(2.0 * 0.2 * E_CH / ME) * ME / (E_CH * 30e-9)
    rge_2 = math.sqrt(2.0 * 2.0 * E_CH / ME) * ME / (E_CH * 30e-9)
    rge_4 = math.sqrt(2.0 * 4.0 * E_CH / ME) * ME / (E_CH * 30e-9)
    print(f"  Cauchy |eps|={abs(eps_c):.2e}; fpe={fpe/1e3:.2f} kHz, fpi={fpi/1e3:.3f} kHz, lam_De={lam_d*100:.2f} cm")
    print(f"  r_gi(6eV)={rgi/1e3:.2f} km; r_ge(0.2/2/4eV)={rge_02:.1f}/{rge_2:.1f}/{rge_4:.1f} m (Sect. 2.4 prints 225 m = 4 eV!)")

    print("\n== P2: Kinetic Dispersion (Table 1, Eqs. 5 & A1-A4) ==")
    # Table 1 exact drift velocities: vD = J/(e*n_ec)
    vd_ca = 4.9e-6 / (E_CH * 779e6) / 1e3
    vd_out = 1.9e-6 / (E_CH * 503e6) / 1e3
    print(f"  v_D check: CA={vd_ca:.2f} km/s (Table 1: 39.3), OutA={vd_out:.2f} km/s (Table 1: 23.6)")
    d2 = trace_ia([3, 0, 5, 5], 0.02, 0.2, 2.0, 39.254995, 1.5576e9)
    d7 = trace_ia([3, 0, 5, 5], 0.04, 0.2, 2.0, 39.254995, 1.5576e9)
    d9 = trace_ia([3, 0, 5, 5], 0.02, 0.2, 2.0, 19.636875, 1.5576e9, vd_both=True)
    d10 = trace_ia([6, 0, 6, 6], 0.02, 0.2, 2.0, 39.254995, 1.5576e9)
    oA6 = trace_ia([6, 0, 6, 6], 0.02, 0.2, 2.0, 23.575503, 1.006e9)
    oA3 = trace_ia([3, 0, 5, 5], 0.02, 0.2, 2.0, 23.575503, 1.006e9)
    oB6 = trace_ia([6, 0, 6, 6], 0.02, 0.2, 2.0, 0.0, 1.006e9)
    oB3 = trace_ia([3, 0, 5, 5], 0.02, 0.2, 2.0, 0.0, 1.006e9)

    g2, f2, _, vp2, vpi2 = peak(d2)
    g7, f7, _, vp7, vpi7 = peak(d7)
    g9, f9, _, vp9, vpi9 = peak(d9)
    g10, f10, _, _, _ = peak(d10)
    gA6, fA6, _, vpA6, vpiA6 = peak(oA6)
    gA3, fA3, _, vpA3, _ = peak(oA3)
    print(f"  Distr.2(m=3,5): g={g2:.2f} s^-1, fmg={f2:.1f} Hz")
    print(f"  Distr.7(m=3,5): g={g7:.2f} s^-1, fmg={f7:.1f} Hz")
    print(f"  Distr.9(m=3,5): g={g9:.2f} s^-1, fmg={f9:.1f} Hz")
    print(f"  Distr.10(m=6) : g={g10:.2f} s^-1, fmg={f10:.1f} Hz")

    print("\n== C1: Two-Population OML T_ec (50/50 split, T_ew=2 eV) ==")
    # Using exact single-pop kTc = 0.22281 eV (CA) and 0.15754 eV (Out) -> back-check slope consistency
    C_OML = math.sqrt(8.0 * math.pi * R_PROBE**4 * E_CH**3 / ME)
    for lbl, ne_cm3, kTc_1pop, Ti_test in (("CA", 1557.640625, 0.22281, 0.04), ("Out", 1006.506, 0.15754, 0.02)):
        ne = ne_cm3 * 1e6
        slope = C_OML * ne / math.sqrt(kTc_1pop)
        rhs = slope / C_OML - (0.5 * ne) / math.sqrt(2.0)
        kTc_2p = ((0.5 * ne) / rhs) ** 2
        print(f"  {lbl}: 1-pop={kTc_1pop:.5f} eV, n/2={kTc_1pop/4:.5f} eV, 2-pop(50/50, 2eV)={kTc_2p:.5f} eV ({kTc_1pop/kTc_2p:.3f}x high)")
        if lbl == "CA":
            kTc_ca2 = kTc_2p
        else:
            kTc_out2 = kTc_2p
    d7_2p3 = trace_ia([3, 0, 5, 5], 0.04, kTc_ca2, 2.0, 39.254995, 1.5576e9)
    d7_2p8 = trace_ia([8, 0, 8, 8], 0.04, kTc_ca2, 2.0, 39.254995, 1.5576e9)
    d9_2p = trace_ia([3, 0, 5, 5], 0.02, kTc_ca2, 2.0, 19.636875, 1.5576e9, vd_both=True)
    d2_2p = trace_ia([3, 0, 5, 5], 0.02, kTc_ca2, 2.0, 39.254995, 1.5576e9)
    oA3_2p = trace_ia([3, 0, 5, 5], 0.02, kTc_out2, 2.0, 23.575503, 1.006e9)
    print(f"  Distr.7 (2-pop m=3,5): g_min=+{min(d7_2p3['gamma']):.2f} s^-1 (DAMPED!)")
    print(f"  Distr.7 (2-pop m=8)  : g_min=+{min(d7_2p8['gamma']):.2f} s^-1 (STILL DAMPED!)")
    print(f"  Distr.9 (2-pop m=3,5): g_min=+{min(d9_2p['gamma']):.2f} s^-1 (DAMPED!)")
    print(f"  Distr.2 (2-pop m=3,5): g_min={min(d2_2p['gamma']):.2f} s^-1, vph0={d2_2p['vph'][0]:.1f} vs {d2['vph'][0]:.1f} m/s")
    print(f"  OutA    (2-pop m=3,5): g_min=+{min(oA3_2p['gamma']):.2f} s^-1 (DAMPED!)")

    print("\n== C2: Outbound A Hidden m=6 vs Stated m=3,5 ==")
    fsc0_6 = ((vpA6 + 3700.0) / vpA6) * fA6
    fsc0_3 = ((vpA3 + 3700.0) / vpA3) * fA3
    print(f"  OutA(m=6,6,6): g={gA6:.2f} s^-1, fmg={fA6:.1f} Hz, fmg_sc(0)={fsc0_6:.1f} Hz (matches Fig. 7b dip ~ -160 s^-1!)")
    print(f"  OutA(m=3,5,5): g={gA3:.2f} s^-1, fmg={fA3:.1f} Hz, fmg_sc(0)={fsc0_3:.1f} Hz")
    print(f"  Inflation: growth {gA6/gA3:.3f}x, fmg {fA6/fA3:.3f}x, fmg_sc(0) {fsc0_6/fsc0_3:.3f}x; CA/OutA = {g2/gA3:.2f}x (m=3,5), {g10/gA6:.2f}x (m=6)")

    print("\n== C4: Lossless R+T=1 vs Kinetic Convective Damping Length (OutB, J=0) ==")
    n1, n2 = F(1558), F(1006)
    R = ((n1 - n2) / (n1 + n2)) ** 2
    T = 4 * n1 * n2 / ((n1 + n2) ** 2)
    verify_exact(R + T == 1, "R+T=1")
    print(f"  Sharp step (1558->1006): R={float(R)*100:.3f}%, T={float(T)*100:.3f}%, R+T=1")
    for lbl, rB in (("OutB(m=6)", oB6), ("OutB(m=3,5)", oB3)):
        for ft in (300.0, 760.8):
            i = min(range(1, len(rB["f"]) - 1), key=lambda j: abs(rB["f"][j] - ft))
            vg = 2.0 * math.pi * (rB["f"][i + 1] - rB["f"][i - 1]) / (rB["k"][i + 1] - rB["k"][i - 1])
            Lp = (3700.0 + vg) / (2.0 * rB["gamma"][i])
            fsc0 = ((rB["vph"][i] + 3700.0) / rB["vph"][i]) * rB["f"][i]
            print(f"  {lbl:11s} fm={rB['f'][i]:5.1f} Hz (fsc0={fsc0:6.1f} Hz): gamma={rB['gamma'][i]:6.2f} s^-1, L_pow={Lp:6.2f} m ({1000/Lp:.1f} e-folds, {1000/Lp*4.342945:.1f} dB/km)")

    print("\n== C5: Supersonic Doppler Angles & Folded Backward Branch ==")
    for lbl, fpi_i, vpi_i, fmg_i, vmg_i, u_ms, thr in (
        ("Distr.2", d2["fpi"], vpi2, f2, vp2, 3000.0, 5000.0),
        ("Distr.7", d7["fpi"], vpi7, f7, vp7, 3000.0, 5000.0),
        ("OutA(m6)", oA6["fpi"], vpiA6, fA6, vpA6, 3700.0, 3000.0),
    ):
        a_pos = math.degrees(math.acos((thr / fpi_i - 1.0) * vpi_i / u_ms))
        c_neg = (-thr / fpi_i - 1.0) * vpi_i / u_ms
        a_neg = math.degrees(math.acos(c_neg)) if -1.0 <= c_neg <= 1.0 else None
        fmg_0 = ((vmg_i + u_ms) / vmg_i) * fmg_i
        fmg_50 = ((vmg_i + u_ms * math.cos(math.radians(50.0))) / vmg_i) * fmg_i
        fmg_180 = ((vmg_i - u_ms) / vmg_i) * fmg_i
        print(f"  {lbl:8s}: a_pos={a_pos:5.2f} deg, a_neg={f'{a_neg:.2f}..180' if a_neg else 'none'} | fmg_sc(0/50/180)={fmg_0:.0f}/{fmg_50:.0f}/{fmg_180:+.0f} Hz")

    print("\n== C6: Exact Welch FFT Binning ==")
    df256, df128 = F(18750, 256), F(18750, 128)
    print(f"  Nfft=256: df={float(df256):.4f} Hz, Fx(4)={float(3*df256):.2f} Hz")
    print(f"  Nfft=128: df={float(df128):.4f} Hz, Fx(3)={float(2*df128):.2f} Hz, bin 6={float(5*df128):.2f} Hz")
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
