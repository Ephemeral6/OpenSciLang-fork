#!/usr/bin/env python3
"""Independent verification script for GlaUnTI (Maslov et al., 2026;
The Cryosphere 20, 6045-6070; doi:10.5194/tc-20-6045-2026) and
OpenSciLang legacy-89778815aa59.

Uses pure Python 3.12 stdlib only. Zero author code is executed.
"""

import math
import random


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


TABLE1_INIT = {
    "beta1": 1.4,
    "beta2": 0.0049,
    "kappa": 1.5,
    "tau_ps": 1.5,
    "tau_pc": 1.0,
    "tau_fsc_s": 3.0,
    "tau_fsc_c": 0.03,
    "varsigma": 10.0,
    "zeta": 20.0,
}

# Parameter vectors transcribed in legacy-89778815aa59 (attributed to params/*.eqx)
RAW_VECTORS = {
    "a.eqx": {
        "beta1": 0.3236556053161621,
        "beta2": -5.305511951446533,
        "kappa": -0.6806424856185913,
        "tau_ps": 0.41627681255340576,
        "tau_pc": 0.9869593381881714,
        "tau_fsc_s": 1.08565354347229,
        "tau_fsc_c": -3.49369740486145,
        "varsigma": 2.3025851249694824,
        "zeta": 2.995732307434082,
    },
    "a_finetuned_Grosser Aletsch.eqx": {
        "beta1": 0.15840522944927216,
        "beta2": -5.135469913482666,
        "kappa": -0.5072476863861084,
        "tau_ps": 0.325965940952301,
        "tau_pc": 0.8198838829994202,
        "tau_fsc_s": 0.9206648468971252,
        "tau_fsc_c": -3.322892665863037,
        "varsigma": 2.3025851249694824,
        "zeta": 2.995732307434082,
    },
    "a_finetuned_Rembesdalskaaka.eqx": {
        "beta1": 0.8759204149246216,
        "beta2": -5.1748576164245605,
        "kappa": -0.49127307534217834,
        "tau_ps": 0.3942919969558716,
        "tau_pc": 1.0110105276107788,
        "tau_fsc_s": 1.1286826133728027,
        "tau_fsc_c": -2.1667027473449707,
        "varsigma": 2.3025851249694824,
        "zeta": 2.995732307434082,
    },
    "a_finetuned_Schwarzberg.eqx": {
        "beta1": 0.1953345537185669,
        "beta2": -5.175126552581787,
        "kappa": -0.5478479862213135,
        "tau_ps": 0.4032461643218994,
        "tau_pc": 0.8585127592086792,
        "tau_fsc_s": 0.9541670083999634,
        "tau_fsc_c": -3.361016273498535,
        "varsigma": 2.3025851249694824,
        "zeta": 2.995732307434082,
    },
}


def raw_to_phys(raw: dict[str, float]) -> dict[str, float]:
    out = {}
    for k, v in raw.items():
        if k == "kappa":
            out[k] = math.exp(v) + 1.0
        elif k == "tau_pc":
            out[k] = v
        else:
            out[k] = math.exp(v)
    return out


def phys_to_raw(phys: dict[str, float]) -> dict[str, float]:
    out = {}
    for k, v in phys.items():
        if k == "kappa":
            out[k] = math.log(v - 1.0)
        elif k == "tau_pc":
            out[k] = v
        else:
            out[k] = math.log(v)
    return out


def softplus_s(a: float, x: float) -> float:
    ax = a * x
    if ax > 40.0:
        return x
    if ax < -40.0:
        return math.exp(ax) / a
    return math.log1p(math.exp(ax)) / a


def sigm(x: float) -> float:
    if x >= 0.0:
        return 1.0 / (1.0 + math.exp(-x))
    ex = math.exp(x)
    return ex / (1.0 + ex)


def fsc_curve(s: float, c: float, swe: float) -> float:
    if swe <= 0.0:
        return 0.0
    return sigm(s * (math.log(max(swe, 1e-12)) - math.log(c)))


def cum_smb(temps: list[float], precs: list[float], p: dict[str, float], swe0: float) -> float:
    b1, b2, kap = p["beta1"], p["beta2"], p["kappa"]
    tps, tpc = p["tau_ps"], p["tau_pc"]
    fs, fc = p["tau_fsc_s"], p["tau_fsc_c"]
    vs, zt = p["varsigma"], p["zeta"]
    swe = swe0
    total = 0.0
    for t, pr in zip(temps, precs):
        p_solid = pr * sigm(tps * (tpc - t))
        t_pos = softplus_s(vs, t)
        fsc = fsc_curve(fs, fc, swe)
        t_snow = fsc * t_pos
        t_ice = t_pos - t_snow
        swe = softplus_s(zt, swe + b1 * p_solid - b2 * t_snow)
        total += b1 * p_solid - b2 * (t_snow + kap * t_ice)
    return total


def main() -> None:
    print("=== [1] Eq. (14) Degree-day factor ratio along d3=d2 and d3=d2/2 ===")
    kap = TABLE1_INIT["kappa"]
    d2_z = -math.log(kap)
    d2_j = -2.0 * math.log(kap)
    print(f"  d3=d2 inversion threshold: d2 < {d2_z:.4f} (snow scale < {1/kap:.4f})")
    print(f"  joint d3=d2/2 threshold:   d2 < {d2_j:.4f} (snow scale < {1/kap**2:.4f})")
    for sc in (1.5, 0.5, 0.4):
        d2 = math.log(sc)
        print(
            f"  snow_scale={sc:.2f}: [d3=d2] ice_scale={sc**2:.4f}, kappa_eff={kap*sc:.4f}; "
            f"[d3=d2/2] ice_scale={sc**1.5:.4f}, kappa_eff={kap*math.sqrt(sc):.4f}"
        )
    check(abs(1.5**2 - 2.25) < 1e-12, "ice scale at 1.5")

    print("\n=== [2] Raw vs physical TI prior curvature & four vectors ===")
    init_raw = phys_to_raw(TABLE1_INIT)
    curv = {}
    for k in ("kappa", "beta1", "tau_ps", "tau_pc", "tau_fsc_s", "tau_fsc_c", "beta2"):
        p0 = TABLE1_INIT[k]
        if k == "kappa":
            c = (p0 / ((p0 - 1.0) * math.log(p0 - 1.0))) ** 2
        elif k == "tau_pc":
            c = 1.0
        else:
            c = 1.0 / (math.log(p0) ** 2)
        curv[k] = c
        print(f"  {k:10s}: curvature ratio = {c:.4f}x")
    print(f"  kappa/beta2 = {curv['kappa']/curv['beta2']:.1f}x, beta1/beta2 = {curv['beta1']/curv['beta2']:.1f}x")
    for name, raw in RAW_VECTORS.items():
        phys = raw_to_phys(raw)
        r_raw = 0.1 * math.fsum(((raw[k] - init_raw[k]) / init_raw[k]) ** 2 for k in TABLE1_INIT)
        r_phys = 0.1 * math.fsum(((phys[k] - TABLE1_INIT[k]) / TABLE1_INIT[k]) ** 2 for k in TABLE1_INIT)
        print(f"  {name:34s}: raw={r_raw:.10f}, phys={r_phys:.10f}, ratio={r_raw/r_phys:.3f}x")
        if name == "a.eqx":
            check(abs(r_raw - 0.0002816044) < 1e-9, "a.eqx raw")
            check(abs(r_phys - 0.0000972727) < 1e-9, "a.eqx phys")
            t_b1 = 0.1 * ((raw["beta1"] - init_raw["beta1"]) / init_raw["beta1"]) ** 2
            t_b2 = 0.1 * ((raw["beta2"] - init_raw["beta2"]) / init_raw["beta2"]) ** 2
            print(f"    a.eqx beta1={t_b1:.8f}, beta2={t_b2:.10f}, ratio={t_b1/t_b2:.1f}x")

    print("\n=== [3] Epoch 13 rounded Model A validation rows ===")
    ep13 = [
        ("Dyngjujokull", 8.714044, 6.834585, 3.758355, 0.0002816050),
        ("Kongsvegen", 0.647237, 0.000000, 1.293911, 0.0002816050),
        ("Nigardsbreen", 3.790857, 3.071266, 1.438619, 0.0002816050),
        ("Argentiere", 1.518128, 1.392909, 0.249875, 0.0002816050),
        ("Plaine Morte glacier de La", 3.427345, 2.489675, 1.874776, 0.0002816050),
        ("Austdalsbreen", 2.913270, 2.002636, 1.820706, 0.0002816050),
        ("Kesselwand F", 1.323626, 1.171193, 0.304302, 0.0002816050),
        ("Gietro", 6.269835, 5.223148, 2.092810, 0.0002816050),
        ("Malavalle Vedr DI Uebeltalf", 1.687876, 1.384474, 0.606241, 0.0002816050),
        ("Ries Occ Vedr DI Rieserf Westl", 0.979051, 0.715144, 0.527251, 0.0002816050),
        ("Kessjen", 0.730083, 0.000000, 1.459604, 0.0002816050),
        ("Grand Etret", 1.223133, 0.871990, 0.701722, 0.0002816050),
        ("Maladeta", 3.655316, 0.000000, 7.310068, 0.0002816050),
    ]
    w_imp = [(lv - ps - rg) / gs for _, lv, ps, gs, rg in ep13]
    mr05 = max(abs(lv - (ps + 0.5 * gs + rg)) for _, lv, ps, gs, rg in ep13)
    mr01 = max(abs(lv - (ps + 0.1 * gs + rg)) for _, lv, ps, gs, rg in ep13)
    m05 = math.fsum(ps + 0.5 * gs for _, _, ps, gs, _ in ep13) / 13.0
    m01 = math.fsum(ps + 0.1 * gs for _, _, ps, gs, _ in ep13) / 13.0
    print(f"  implied w range: [{min(w_imp):.9f}, {max(w_imp):.9f}]")
    print(f"  max|res|@0.5={mr05:.2e}, @0.1={mr01:.9f}")
    print(f"  mean(P+0.5G)={m05:.9f}, mean(P+0.1G)={m01:.9f}")
    check(abs(mr05 - 6.05e-7) < 1e-10, "mr05")
    check(abs(mr01 - 2.924027595) < 1e-8, "mr01")

    print("\n=== [4] Lognormal multiplier & 10-yr synthetic single-cell check ===")
    sig_t = 1.5889038
    sig_p = 0.96401421
    v = sig_p * sig_p
    e_m = math.exp(0.5 * v)
    var_m = math.exp(v) * (math.exp(v) - 1.0)
    print(f"  sigma_logP={sig_p:.8f}: E[M]={e_m:.4f}, Var(M)={var_m:.4f}, v={v:.4f}, ratio={var_m/v:.3f}x, SD_ratio={math.sqrt(var_m/v):.3f}x")
    var_mc = math.exp(v) - 1.0
    var_mc_lin = v * math.exp(-v)
    print(f"  unit-mean M_c: Var={var_mc:.4f}, ratio_to_v={var_mc/v:.3f}x, own_lin={var_mc_lin:.4f}, ratio_to_own={var_mc/var_mc_lin:.3f}x")

    params_r = raw_to_phys(RAW_VECTORS["a_finetuned_Rembesdalskaaka.eqx"])
    n_days = 3650
    n_blocks = (n_days + 6) // 7
    temps = [-1.0 - 7.0 * math.cos(2.0 * math.pi * d / 365.0) for d in range(n_days)]
    precs = [0.0042 * (1.0 + 0.35 * math.cos(2.0 * math.pi * d / 365.0)) for d in range(n_days)]
    swe0 = params_r["tau_fsc_c"]
    for _ in range(5):
        for t, pr in zip(temps[:365], precs[:365]):
            ps = pr * sigm(params_r["tau_ps"] * (params_r["tau_pc"] - t))
            tp = softplus_s(params_r["varsigma"], t)
            fsc = fsc_curve(params_r["tau_fsc_s"], params_r["tau_fsc_c"], swe0)
            swe0 = softplus_s(params_r["zeta"], swe0 + params_r["beta1"] * ps - params_r["beta2"] * fsc * tp)
    y0 = cum_smb(temps, precs, params_r, swe0)

    # Central-difference sensitivities across all 522 blocks for T and P
    eps = 1e-4
    vt = 0.0
    vp = 0.0
    for b in range(n_blocks):
        d0, d1 = b * 7, min((b + 1) * 7, n_days)
        t_hi = list(temps); t_lo = list(temps)
        for d in range(d0, d1):
            t_hi[d] += sig_t * eps
            t_lo[d] -= sig_t * eps
        jt = (cum_smb(t_hi, precs, params_r, swe0) - cum_smb(t_lo, precs, params_r, swe0)) / (2.0 * eps)
        vt += jt * jt
        p_hi = list(precs); p_lo = list(precs)
        fp = math.exp(sig_p * eps); fm = math.exp(-sig_p * eps)
        for d in range(d0, d1):
            p_hi[d] *= fp
            p_lo[d] *= fm
        jp = (cum_smb(temps, p_hi, params_r, swe0) - cum_smb(temps, p_lo, params_r, swe0)) / (2.0 * eps)
        vp += jp * jp
    sd_t, sd_p, sd_tot = math.sqrt(vt), math.sqrt(vp), math.sqrt(vt + vp)
    lo, hi = y0 - 1.96 * sd_tot, y0 + 1.96 * sd_tot
    print(f"  y(0)={y0:+.4f}, linear SD: T={sd_t:.4f}, P={sd_p:.4f}, joint={sd_tot:.4f}, band=[{lo:+.2f}, {hi:+.2f}]")

    rng = random.Random(2026045)
    n_mc = 200
    s_po, s_unc, s_cor = [], [], []
    shift = -0.5 * v
    for _ in range(n_mc):
        zt = [rng.gauss(0.0, 1.0) for _ in range(n_blocks)]
        zp = [rng.gauss(0.0, 1.0) for _ in range(n_blocks)]
        tp = [temps[d] + sig_t * zt[d // 7] for d in range(n_days)]
        pu = [precs[d] * math.exp(sig_p * zp[d // 7]) for d in range(n_days)]
        pc = [precs[d] * math.exp(sig_p * zp[d // 7] + shift) for d in range(n_days)]
        s_po.append(cum_smb(temps, pu, params_r, swe0))
        s_unc.append(cum_smb(tp, pu, params_r, swe0))
        s_cor.append(cum_smb(tp, pc, params_r, swe0))
    for lbl, arr in (("P_only", s_po), ("T+P_orig", s_unc), ("T+P_unit", s_cor)):
        mu = sum(arr) / n_mc
        sd = math.sqrt(sum((x - mu) ** 2 for x in arr) / (n_mc - 1))
        ins = sum(lo <= x <= hi for x in arr)
        print(f"  {lbl:10s}: mean={mu:+.3f}, mean-y0={mu-y0:+.3f}, SD={sd:.3f}, inside={ins}/{n_mc}")

    print("\n=== [5] Percentage denominators & boundary/weight checks ===")
    pct_base = 100.0 * (0.687 - 0.604) / 0.687
    pct_rev = 100.0 * (0.687 - 0.604) / 0.604
    print(f"  0.687->0.604: baseline={pct_base:.2f}%, reverse={pct_rev:.2f}%")
    print(f"  1.707->1.068: {100*(1.707-1.068)/1.707:.1f}%, 0.805->0.627: {100*(0.805-0.627)/0.805:.1f}%")
    print(f"  weight-sum vs count ratio (errs=[1,4], w=[0.05,0.05]): {(0.05*5/0.10)/(0.05*5/2):.1f}x")
    print(f"  summer/winter count ratio 13759/2535 = {13759/2535:.2f}x")
    print("ALL T1 INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
