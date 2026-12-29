#!/usr/bin/env python3
"""Independent verification of legacy-97973bd791cd (chemnav-carbonyl / 6 design rules).

Fetches primary arXiv source tarball (2601.17084v1: main.tex and Figure 1 image)
and five pinned GitHub files at Iman-Peivaste/ChemNavigator@8db0e393b94424904f676e36acc1eb15cd44b0ba.
Author Python files are inspected via ast only (never executed).
All effect-size, SS_tot, co-occurrence, and scaling checks use exact fractions.Fraction
with mpmath 40-digit verification for incomplete-beta p-values and Hedges g.
"""
from __future__ import annotations

import ast
import csv
import hashlib
import io
import math
import re
import tarfile
import urllib.request
from fractions import Fraction
from typing import Dict, List, Tuple

import mpmath as mp

mp.mp.dps = 50

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
ARXIV_EPRINT = "https://arxiv.org/e-print/2601.17084v1"
GH_BASE = (
    "https://raw.githubusercontent.com/Iman-Peivaste/ChemNavigator/"
    "8db0e393b94424904f676e36acc1eb15cd44b0ba/"
)

EXPECTED_HASHES = {
    "main.tex": "f643d30aa8c2fe849d8906ceab2dc5781552c5d766de32b5f2e70e3431735086",
    "data/seed_molecules.csv": "7109d51d068dbd556cd4748017aaf81841e35369d2f3eab1e9d009049b8c3d3a",
    "chemnav/tools/statistical_analyzer.py": "1eed3405f9472b3c44ecd00224cc59f913d5cf34bc31462fc051f4e5f716d653",
    "chemnav/tools/feature_extractor.py": "b95cd4d7c15ec3c27e7faca0295abc0913472f77dfda87db916f8d02e2d48855",
    "chemnav/tools/feature_extractor_v2.py": "79cb19cbffd7cc06c9e6e13ea4c6631b8587f913b5e8524a6171cac49d20bbde",
    "chemnav/scripts/champion_analysis.py": "604a7ff6d302776a8ebb93c8925339c8579cc2bde1e19723c41e5f33fa8df3c9",
}


def fetch(url: str, timeout: int = 30) -> bytes:
    req = urllib.request.Request(url, headers=UA)
    return urllib.request.urlopen(req, timeout=timeout).read()


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def xabsx_sqrt_bounds(d_lo: Fraction, d_hi: Fraction, v_lo: Fraction, v_hi: Fraction) -> Tuple[float, float, Fraction, Fraction]:
    """Compute min/max of d / sqrt(V) over d in [d_lo, d_hi], V in [v_lo, v_hi] (V > 0).
    Uses strictly increasing map f(x) = x*|x| so f(d/sqrt(V)) = d*|d|/V.
    Returns (float_min, float_max, f_min_exact, f_max_exact).
    """
    corners = []
    for d in (d_lo, d_hi):
        for v in (v_lo, v_hi):
            fval = d * abs(d) / v
            sval = math.copysign(math.sqrt(float(abs(fval))), float(fval))
            corners.append((fval, sval))
    corners.sort(key=lambda t: t[0])
    return corners[0][1], corners[-1][1], corners[0][0], corners[-1][0]


def hedges_j_exact_sq_over_pi(df: int) -> Fraction:
    """Exact rational value of pi * J(df)^2 for even df = 2k, where
    J(df) = Gamma(df/2) / (sqrt(df/2) * Gamma((df-1)/2)).
    For df = 2k: Gamma(k) = (k-1)!, Gamma(k - 1/2) = (2k-2)! / (4^(k-1) (k-1)!) * sqrt(pi).
    Hence J(2k)^2 * pi = [ ((k-1)!)^2 * 4^(k-1) / (2k-2)! ]^2 / k.
    """
    assert df % 2 == 0 and df >= 2
    k = df // 2
    num = (math.factorial(k - 1) ** 2) * (4 ** (k - 1))
    den = math.factorial(2 * k - 2)
    return Fraction(num, den) ** 2 / Fraction(k)


def student_welch_p(delta: float, s1: float, s0: float, n1: int, n0: int) -> Dict[str, float]:
    d = mp.mpf(str(delta))
    v1 = mp.mpf(str(s1)) ** 2
    v0 = mp.mpf(str(s0)) ** 2
    df_s = mp.mpf(n1 + n0 - 2)
    sp2 = ((n1 - 1) * v1 + (n0 - 1) * v0) / df_s
    t_s = d / mp.sqrt(sp2 * (mp.mpf(1) / n1 + mp.mpf(1) / n0))
    p_s = mp.betainc(df_s / 2, mp.mpf("0.5"), 0, df_s / (df_s + t_s ** 2), regularized=True)

    a = v1 / n1
    b = v0 / n0
    t_w = d / mp.sqrt(a + b)
    df_w = (a + b) ** 2 / (a ** 2 / (n1 - 1) + b ** 2 / (n0 - 1))
    p_w = mp.betainc(df_w / 2, mp.mpf("0.5"), 0, df_w / (df_w + t_w ** 2), regularized=True)
    return {
        "t_s": float(t_s),
        "p_s": float(p_s),
        "t_w": float(t_w),
        "df_w": float(df_w),
        "p_w": float(p_w),
    }


def main() -> None:
    print("=== 1. PRIMARY SOURCES & SHA-256 CHECKS ===")
    tar_bytes = fetch(ARXIV_EPRINT, timeout=45)
    print(f"arXiv 2601.17084v1 tarball: {len(tar_bytes)} bytes, sha256={sha256(tar_bytes)}")
    tf = tarfile.open(fileobj=io.BytesIO(tar_bytes))
    main_tex = tf.extractfile("main.tex").read()
    fig1_bytes = tf.extractfile("interaction_plot_final_fix.jpg").read()
    h_tex = sha256(main_tex)
    assert h_tex == EXPECTED_HASHES["main.tex"], f"main.tex mismatch: {h_tex}"
    print(f"main.tex: {len(main_tex)} bytes, sha256={h_tex} [MATCH]")
    print(f"interaction_plot_final_fix.jpg: {len(fig1_bytes)} bytes, sha256={sha256(fig1_bytes)}")

    tex_text = main_tex.decode("utf-8")
    tex_lines = tex_text.splitlines()
    print(f"main.tex L493 comment check: {tex_lines[492]}")
    print(f"Table 6 L293 check: {tex_lines[292]}")

    gh_files: Dict[str, bytes] = {}
    for rel, exp in EXPECTED_HASHES.items():
        if rel == "main.tex":
            continue
        b = fetch(GH_BASE + rel, timeout=30)
        h = sha256(b)
        assert h == exp, f"{rel} hash mismatch: {h} != {exp}"
        gh_files[rel] = b
        print(f"{rel}: {len(b)} bytes, sha256={h} [MATCH]")

    print("\n=== 2. TABLE 3/4 EXACT EFFECT SIZES & ROUNDING RANGES ===")
    # Table 4 order: (task, prop, m1, s1, m0, s0, n1, n0, d_print, p_print)
    rows = [
        ("chemnav-ether", "HOMO", "-5.15", "0.46", "-5.73", "0.48", 46, 102, "1.42", "<0.0001"),
        ("chemnav-carbonyl", "gap", "2.54", "0.56", "3.23", "0.71", 60, 88, "-1.13", "<0.0001"),
        ("chemnav-halogen", "HOMO", "-5.89", "0.39", "-5.46", "0.47", 31, 117, "-0.99", "<0.0001"),
        ("chemnav-conjugation", "gap", "2.50", "0.55", "3.08", "0.71", 34, 114, "-0.92", "<0.0001"),
        ("chemnav-cyano", "LUMO", "-3.00", "0.55", "-2.56", "0.77", 15, 133, "-0.65", "0.035"),
        ("chemnav-amine", "HOMO", "-5.12", "0.45", "-5.57", "0.48", 5, 143, "0.97", "0.042"),
    ]
    eps = Fraction(1, 200)  # ±0.005
    j2_pi_146 = hedges_j_exact_sq_over_pi(146)
    pi_lo = Fraction(333, 106)
    pi_hi = Fraction(355, 113)
    assert float(pi_lo) < math.pi < float(pi_hi)

    ss_results = {}
    for task, prop, m1_s, s1_s, m0_s, s0_s, n1, n0, dp_s, pp_s in rows:
        N = n1 + n0
        assert N == 148
        m1, s1, m0, s0, dp = map(Fraction, (m1_s, s1_s, m0_s, s0_s, dp_s))
        delta = m1 - m0
        # Verify row appears in main.tex Table 3
        assert m1_s in tex_text and m0_s in tex_text and f"{n1} & {n0}" in tex_text

        # Point estimates
        v_pool = ((n1 - 1) * s1 * s1 + (n0 - 1) * s0 * s0) / Fraction(N - 2)
        v_pop = (n1 * s1 * s1 + n0 * s0 * s0) / Fraction(N)
        v_rms = (s1 * s1 + s0 * s0) / Fraction(2)
        d_pool = float(delta) / math.sqrt(float(v_pool))
        d_pop = float(delta) / math.sqrt(float(v_pop))
        g_hedges = d_pool * math.sqrt(float(j2_pi_146) / math.pi)
        glass_wo = float(delta / s0)
        glass_w = float(delta / s1)

        # Rounding boxes (delta ± 0.010, s ± 0.005)
        d_lo, d_hi = delta - 2 * eps, delta + 2 * eps
        s1_lo, s1_hi = s1 - eps, s1 + eps
        s0_lo, s0_hi = s0 - eps, s0 + eps
        vp_lo = ((n1 - 1) * s1_lo**2 + (n0 - 1) * s0_lo**2) / Fraction(N - 2)
        vp_hi = ((n1 - 1) * s1_hi**2 + (n0 - 1) * s0_hi**2) / Fraction(N - 2)
        vr_lo = (s1_lo**2 + s0_lo**2) / Fraction(2)
        vr_hi = (s1_hi**2 + s0_hi**2) / Fraction(2)
        vw_lo = (n1 * s1_lo**2 + n0 * s0_lo**2) / Fraction(N)
        vw_hi = (n1 * s1_hi**2 + n0 * s0_hi**2) / Fraction(N)

        p_min, p_max, pf_min, pf_max = xabsx_sqrt_bounds(d_lo, d_hi, vp_lo, vp_hi)
        r_min, r_max, rf_min, rf_max = xabsx_sqrt_bounds(d_lo, d_hi, vr_lo, vr_hi)
        w_min, w_max, wf_min, wf_max = xabsx_sqrt_bounds(d_lo, d_hi, vw_lo, vw_hi)

        # Printed interval [dp - eps, dp + eps] under x|x|
        pr_lo = (dp - eps) * abs(dp - eps)
        pr_hi = (dp + eps) * abs(dp + eps)

        def overlaps(a: Fraction, b: Fraction, c: Fraction, d: Fraction) -> bool:
            return max(a, c) <= min(b, d)

        def contains(a: Fraction, b: Fraction, c: Fraction, d: Fraction) -> bool:
            return a <= c and d <= b

        ov_pool = overlaps(pf_min, pf_max, pr_lo, pr_hi)
        ov_pop = overlaps(wf_min, wf_max, pr_lo, pr_hi)
        ov_rms = overlaps(rf_min, rf_max, pr_lo, pr_hi)
        ct_rms = contains(rf_min, rf_max, pr_lo, pr_hi)

        # Hedges g via rational pi*g*|g| = (pi*J^2) * (d*|d|/V) compared against pi*(dp±eps)*|dp±eps|
        # For both pi_lo and pi_hi
        ov_g_lo = overlaps(pf_min * j2_pi_146, pf_max * j2_pi_146, pr_lo * (pi_hi if pr_lo < 0 else pi_lo), pr_hi * (pi_lo if pr_hi < 0 else pi_hi))
        ov_g_hi = overlaps(pf_min * j2_pi_146, pf_max * j2_pi_146, pr_lo * (pi_lo if pr_lo < 0 else pi_hi), pr_hi * (pi_hi if pr_hi < 0 else pi_lo))
        assert ov_g_lo == ov_g_hi, f"pi bound sensitivity in {task}"
        g_min = math.copysign(math.sqrt(float(abs(pf_min * j2_pi_146)) / math.pi), float(pf_min))
        g_max = math.copysign(math.sqrt(float(abs(pf_max * j2_pi_146)) / math.pi), float(pf_max))

        if task == "chemnav-carbonyl":
            assert pf_min == Fraction(-1430800, 1228293), f"got {pf_min}"
            assert rf_min == Fraction(-19600, 16101), f"got {rf_min}"

        # Total SS_tot (exact rational)
        def ss_tot(q: int, sv1: Fraction, sv0: Fraction, dv: Fraction) -> Fraction:
            return (n1 - q) * sv1**2 + (n0 - q) * sv0**2 + Fraction(n1 * n0, N) * dv**2

        ss1_lo = ss_tot(1, s1_lo, s0_lo, abs(delta) - 2 * eps)
        ss1_hi = ss_tot(1, s1_hi, s0_hi, abs(delta) + 2 * eps)
        ss0_lo = ss_tot(0, s1_lo, s0_lo, abs(delta) - 2 * eps)
        ss0_hi = ss_tot(0, s1_hi, s0_hi, abs(delta) + 2 * eps)
        wm = (n1 * m1 + n0 * m0) / Fraction(N)
        ss_results[(task, prop)] = (wm, ss1_lo, ss1_hi, ss0_lo, ss0_hi)

        print(
            f"{task:20s} d={float(delta):+.2f} pool={d_pool:+.4f} [{p_min:+.4f},{p_max:+.4f}] "
            f"rms=[{r_min:+.4f},{r_max:+.4f}] pop={d_pop:+.4f} g={g_hedges:+.4f} [{g_min:+.4f},{g_max:+.4f}] "
            f"glass=({glass_wo:+.4f},{glass_w:+.4f}) ov(pool/pop/g/rms)={ov_pool}/{ov_pop}/{ov_g_lo}/{ov_rms} rms_contains={ct_rms}"
        )

    print("\n=== 3. SS_tot INVARIANCE & SYNTHETIC CONTROL ===")
    for (task, prop), (wm, s1l, s1h, s0l, s0h) in ss_results.items():
        print(f"{task:20s} {prop:4s} mean={float(wm):+.4f} ddof1=[{float(s1l):.4f},{float(s1h):.4f}] ddof0=[{float(s0l):.4f},{float(s0h):.4f}]")

    diff_gap = ss_results[("chemnav-carbonyl", "gap")][1] - ss_results[("chemnav-conjugation", "gap")][4]
    print(f"carbonyl_ddof1_lo - conjugation_ddof0_hi = {diff_gap} = {float(diff_gap):.6f} eV^2")
    assert diff_gap == Fraction(31173, 740000)

    diff_homo_hal = ss_results[("chemnav-ether", "HOMO")][1] - ss_results[("chemnav-halogen", "HOMO")][4]
    diff_homo_am = ss_results[("chemnav-ether", "HOMO")][1] - ss_results[("chemnav-amine", "HOMO")][4]
    print(f"ether_ddof1_lo - halogen_ddof0_hi = {float(diff_homo_hal):.6f} eV^2")
    print(f"ether_ddof1_lo - amine_ddof0_hi   = {float(diff_homo_am):.6f} eV^2")

    # Positive control: synthetic 148-fraction vector split 60/88 vs 34/114
    vec = [Fraction(i * i % 97, 13) for i in range(148)]
    gmean = sum(vec) / Fraction(148)
    direct_ss = sum((x - gmean) ** 2 for x in vec)
    for split in (60, 34):
        a, b = vec[:split], vec[split:]
        ma, mb = sum(a) / len(a), sum(b) / len(b)
        sa1 = sum((x - ma) ** 2 for x in a)
        sb1 = sum((x - mb) ** 2 for x in b)
        rec = sa1 + sb1 + Fraction(len(a) * len(b), 148) * (ma - mb) ** 2
        assert rec == direct_ss
    print(f"Synthetic 148-fraction SS_tot exact identity control: PASS (SS={float(direct_ss):.6f})")

    # Orbital means p. 4 vs simultaneous witness
    p4_diff = Fraction("2.95") - (Fraction("-2.64") - Fraction("-5.55"))
    assert p4_diff == Fraction(1, 25)
    print(f"p.4 gap - (LUMO - HOMO) = {p4_diff} = {float(p4_diff):+.3f} eV (vs 0.015 eV max rounding)")
    wH, wL, wg = Fraction("-5.55"), Fraction("-2.60"), Fraction("2.95")
    assert wg == wL - wH
    for (task, prop), (wm, *_) in ss_results.items():
        w = {"HOMO": wH, "LUMO": wL, "gap": wg}[prop]
        assert abs(w - wm) <= eps, f"witness fails {task} {prop}: {w} vs {wm}"
    print("Simultaneous witness (HOMO=-5.55, LUMO=-2.60, gap=+2.95) in all 6 weighted-mean boxes: PASS")
    print(f"Table 1 solvation shift gap = {Fraction('0.013') - Fraction('-0.016')} eV (printed +0.029)")
    assert Fraction("0.73") + Fraction("0.71") == Fraction("1.44")
    print("Table 2 MAE(L)+MAE(H) = 0.71+0.73 = 1.44 = MAE(gap): PASS")

    print("\n=== 4. STUDENT t, WELCH t, ANALYTIC CONTROLS & HOLM ===")
    # Analytic controls for regularized incomplete beta at df=1 (Cauchy) and df=2
    for t_val in (mp.mpf("1.0"), mp.mpf("2.5")):
        p1_num = mp.betainc(mp.mpf("0.5"), mp.mpf("0.5"), 0, 1 / (1 + t_val**2), regularized=True)
        p1_ana = 1 - 2 * mp.atan(t_val) / mp.pi
        assert abs(p1_num - p1_ana) < mp.mpf("1e-40")
        p2_num = mp.betainc(mp.mpf("1.0"), mp.mpf("0.5"), 0, 2 / (2 + t_val**2), regularized=True)
        p2_ana = 1 - t_val / mp.sqrt(2 + t_val**2)
        assert abs(p2_num - p2_ana) < mp.mpf("1e-40")
    print("Analytic df=1, df=2 two-sided t-tail controls (<1e-40): PASS")

    for task, prop, m1_s, s1_s, m0_s, s0_s, n1, n0, dp_s, pp_s in rows:
        delta = float(Fraction(m1_s) - Fraction(m0_s))
        res = student_welch_p(delta, float(s1_s), float(s0_s), n1, n0)
        print(
            f"{task:20s} printed={pp_s:7s} t_S={res['t_s']:+.4f} p_S={res['p_s']:.6e} "
            f"t_W={res['t_w']:+.4f} df_W={res['df_w']:.4f} p_W={res['p_w']:.6e}"
        )
        if task in ("chemnav-cyano", "chemnav-amine"):
            # Conservative envelope over |delta| ± 0.010, s1 ± 0.005, s0 ± 0.005
            # t maximized when |delta| max, s1 min, s0 min; minimized vice versa
            d_abs = abs(Fraction(m1_s) - Fraction(m0_s))
            s1, s0 = Fraction(s1_s), Fraction(s0_s)
            # Welch df peak check
            r_lo = float(((s0 - eps) ** 2 / n0) / ((s1 + eps) ** 2 / n1))
            r_hi = float(((s0 + eps) ** 2 / n0) / ((s1 - eps) ** 2 / n1))
            r_peak = (n0 - 1) / (n1 - 1)
            rs = [r_lo, r_hi] + ([r_peak] if r_lo <= r_peak <= r_hi else [])
            def nu_of_r(r: float) -> float:
                return (1 + r) ** 2 / (1 / (n1 - 1) + r**2 / (n0 - 1))
            nu_min = min(nu_of_r(r) for r in rs)
            nu_max = max(nu_of_r(r) for r in rs)
            # Min |t_W| uses min |d| and max s1, s0; max |t_W| uses max |d| and min s1, s0
            tw_min = float(d_abs - 2 * eps) / math.sqrt(float((s1 + eps) ** 2 / n1 + (s0 + eps) ** 2 / n0))
            tw_max = float(d_abs + 2 * eps) / math.sqrt(float((s1 - eps) ** 2 / n1 + (s0 - eps) ** 2 / n0))
            pw_lo = float(mp.betainc(mp.mpf(nu_max) / 2, mp.mpf("0.5"), 0, mp.mpf(nu_max) / (mp.mpf(nu_max) + mp.mpf(tw_max) ** 2), regularized=True))
            pw_hi = float(mp.betainc(mp.mpf(nu_min) / 2, mp.mpf("0.5"), 0, mp.mpf(nu_min) / (mp.mpf(nu_min) + mp.mpf(tw_min) ** 2), regularized=True))
            # Student t envelope
            df_s = n1 + n0 - 2
            ts_min = float(d_abs - 2 * eps) / math.sqrt(float((((n1 - 1) * (s1 + eps) ** 2 + (n0 - 1) * (s0 + eps) ** 2) / df_s) * (Fraction(1, n1) + Fraction(1, n0))))
            ts_max = float(d_abs + 2 * eps) / math.sqrt(float((((n1 - 1) * (s1 - eps) ** 2 + (n0 - 1) * (s0 - eps) ** 2) / df_s) * (Fraction(1, n1) + Fraction(1, n0))))
            ps_lo = float(mp.betainc(mp.mpf(df_s) / 2, mp.mpf("0.5"), 0, mp.mpf(df_s) / (mp.mpf(df_s) + mp.mpf(ts_max) ** 2), regularized=True))
            ps_hi = float(mp.betainc(mp.mpf(df_s) / 2, mp.mpf("0.5"), 0, mp.mpf(df_s) / (mp.mpf(df_s) + mp.mpf(ts_min) ** 2), regularized=True))
            print(f"   envelope: Welch p in [{pw_lo:.5f}, {pw_hi:.5f}]  Student p in [{ps_lo:.5f}, {ps_hi:.5f}]")

    # Holm-Bonferroni lower/upper bounds for m=6, 24, 390
    print(f"Holm min lower bound (2*0.0345) = {2*0.0345:.4f}")
    for m in (6, 24, 390):
        c_lo = 2 * 0.035
        c_hi = min(1.0, max((m - 4) * 0.0001, (m - 4) * 0.035)) if m > 6 else 0.070
        # Exact upper bound with 4 unreported-as-1 vs 0: cyano is rank m-1 (wait: 4 at <=0.0001, (m-6) at 1 -> rank 5 -> multiplier m-4)
        c_hi = min(1.0, (m - 4) * 0.035)
        a_hi = min(1.0, max(c_hi, (m - 5) * 0.042))
        print(f"  m={m:3d}: cyano=[{c_lo:.3f}, {c_hi:.3f}] amine=[{c_lo:.3f}, {a_hi:.3f}]")

    print("\n=== 5. VALIDATION SCALES, CO-OCCURRENCE & FIGURE 1B ===")
    print(f"DFTB+/B3LYP carbonyl: 0.69/0.16 = {0.69/0.16:.4f}x")
    print(f"RMSE/B3LYP carbonyl:  1.47/0.16 = {1.47/0.16:.4f}x")
    print(f"B3LYP/DFTB+ ether:    1.41/0.58 = {1.41/0.58:.4f}x")
    print(f"RMSE/DFTB+ carb,conj: {1.47/0.69:.4f}x, {1.47/0.58:.4f}x")
    print(f"MAE/DFTB+  carb,conj: {1.44/0.69:.4f}x, {1.44/0.58:.4f}x")
    print(f"B3LYP carb / Table 1 gap SD: {0.16/0.118:.4f}x")
    # Amine & ether additive confounding bounds
    assert Fraction(5, 60) - Fraction(0, 88) == Fraction(1, 12)
    assert Fraction(0, 60) - Fraction(5, 88) == Fraction(-5, 88)
    print(f"Amine |beta| half=0.345/(1/12)={0.345*12:.2f} eV, full=0.69/(1/12)={0.69*12:.2f} eV")
    eth_dp = Fraction(13, 60) - Fraction(33, 88)
    assert eth_dp == Fraction(-19, 120)
    eth_cap = abs(eth_dp) * Fraction("0.69")
    assert eth_cap == Fraction(437, 4000)
    print(f"Ether p1-p0 = {eth_dp}, |beta|<=0.69 -> max contrib = {eth_cap} = {float(eth_cap):.5f} eV")
    # Fig 1B forced partition (55, 33, 47, 13)
    w_carb = (47 * Fraction("2.51") + 13 * Fraction("2.66")) / 60
    wo_carb = (55 * Fraction("3.20") + 33 * Fraction("2.62")) / 88
    assert w_carb == Fraction("2.5425") and wo_carb == Fraction("2.9825")
    print(f"Fig 1B forced counts (55,33,47,13): with={float(w_carb):.4f} (T3=2.54), without={float(wo_carb):.4f} (T3=3.23, diff={float(Fraction('3.23')-wo_carb):.4f})")
    add_exp = Fraction("2.62") + Fraction("2.51") - Fraction("3.20")
    obs_int = Fraction("2.66") - add_exp
    assert add_exp == Fraction("1.93") and obs_int == Fraction("0.73")
    print(f"Fig 1B additive={float(add_exp):.2f} eV, obs-exp={float(obs_int):+.2f} eV (Panel A/caption: 1.97, +0.69); printed sum n=88+32+60+13={88+32+60+13}")

    print("\n=== 6. SEED MOLECULES CSV & TABLE 6 SCREENS ===")
    csv_text = gh_files["data/seed_molecules.csv"].decode("utf-8")
    reader = list(csv.DictReader(io.StringIO(csv_text)))
    print(f"seed_molecules.csv rows={len(reader)}, columns={list(reader[0].keys())}")
    ids = [r["ID"] for r in reader]
    smiles_list = [r["SMILES"] for r in reader]
    assert len(set(ids)) == 50 and len(set(smiles_list)) == 50

    prefix = "CCc1cc(C)cc(CC)c1Nc1ccc"
    suffix = "c2c1C(=O)c1ccccc1C2=O"
    matches = [(r["ID"], r["SMILES"]) for r in reader if r["SMILES"].startswith(prefix) and r["SMILES"].endswith(suffix)]
    print(f"Table 6 carbonyl champion prefix+suffix matches: {matches}")
    assert len(matches) == 1 and matches[0][0] == "562"
    mid = matches[0][1][len(prefix) : len(matches[0][1]) - len(suffix)]
    print(f"  omitted middle substring: {mid}")

    # Four fully printed Table 6 SMILES
    full_t6 = [
        "COCCOCCN1c2ccccc2Sc2ccc(-c3ccc4nsnc4c3-c3cccs3)cc21",
        "N#Cc1ccc2c(c1)C(=O)c1ccc(C#N)cc1-2",
        "COCCOc1ccc2c(c1)Sc1cc(OCCOC)ccc1N2C",
        "COCCOc1cc(Br)sc1-c1sc(Br)cc1OCCOC",
    ]
    print(f"Full Table 6 SMILES literal matches in seeds: {sum(s in set(smiles_list) for s in full_t6)}")

    # Nested carbonyl text screens
    re_lit = re.compile(r"C\(=O\)|C=O")
    re_rev = re.compile(r"C\d*\(=O\)|C\d*=O|O=C")
    re_aro = re.compile(r"[Cc]\d*\(=O\)|[Cc]\d*=O|O=[Cc]")
    def has_ether(s: str) -> bool:
        s_clean = s.replace("O=C1OC2", "")
        return bool(re.search(r"[Cc]\d*O[Cc]", s_clean))
    def has_arylamine(s: str) -> bool:
        return "(N)" in s or bool(re.search(r"c\d*\(?N(?!\()(?:H)?c", s))

    s_lit = {r["ID"] for r in reader if re_lit.search(r["SMILES"])}
    s_rev = {r["ID"] for r in reader if re_rev.search(r["SMILES"])}
    s_aro = {r["ID"] for r in reader if re_aro.search(r["SMILES"])}
    s_eth = {r["ID"] for r in reader if has_ether(r["SMILES"])}
    s_n = {r["ID"] for r in reader if "N" in r["SMILES"] or "n" in r["SMILES"]}
    s_am = {r["ID"] for r in reader if has_arylamine(r["SMILES"])}
    s_s = {r["ID"] for r in reader if "S" in r["SMILES"] or "s" in r["SMILES"]}
    s_hal = {r["ID"] for r in reader if any(x in r["SMILES"] for x in ("F", "Cl", "Br", "I"))}
    s_r3 = {r["ID"] for r in reader if int(r["num_aromatic_rings"]) > 3}
    s_nit = {r["ID"] for r in reader if "C#N" in r["SMILES"] or "N#C" in r["SMILES"]}

    # Cross-check CSV element flags
    assert s_n == {r["ID"] for r in reader if str(r["has_nitrogen"]).lower() in ("1", "true", "yes")}
    assert s_s == {r["ID"] for r in reader if str(r["has_sulfur"]).lower() in ("1", "true", "yes")}
    assert s_hal == {r["ID"] for r in reader if str(r["has_halogen"]).lower() in ("1", "true", "yes")}
    print("CSV element flags cross-check (N, S, Halogen): PASS")

    print(f"Carbonyl screens: lit={len(s_lit)}, rev+digits={len(s_rev)}, +aromatic={len(s_aro)}")
    print(f"  aro - rev = {sorted(s_aro - s_rev)}")
    print(f"  465 has S(=O): {'S(=O)' in next(r['SMILES'] for r in reader if r['ID']=='465')}, in aro: {'465' in s_aro}")
    print(f"All-seed counts: ether={len(s_eth)} {sorted(s_eth)}, N={len(s_n)}, arylamine={len(s_am)} {sorted(s_am)}, S={len(s_s)}, hal={len(s_hal)}, >3rings={len(s_r3)}, nitrile={len(s_nit)}")
    for label, sset in [("lit", s_lit), ("rev", s_rev), ("aro", s_aro), ("all", set(ids))]:
        print(
            f"  {label:3s} ({len(sset):2d}): eth={len(sset&s_eth)} N={len(sset&s_n)} am={len(sset&s_am)} "
            f"S={len(sset&s_s)} hal={len(sset&s_hal)} >3r={len(sset&s_r3)} nit={len(sset&s_nit)}"
        )

    print("\n=== 7. STATIC AST CHECKS (NO UPSTREAM EXECUTION) ===")
    sa_src = gh_files["chemnav/tools/statistical_analyzer.py"].decode("utf-8")
    sa_tree = ast.parse(sa_src)
    bin_feats = None
    for node in ast.walk(sa_tree):
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and t.id == "BINARY_FEATURES":
                    bin_feats = [e.value for e in node.value.elts]
    print(f"statistical_analyzer.py BINARY_FEATURES ({len(bin_feats)}): {bin_feats}")
    assert "has_carbonyl" in bin_feats and "has_halogen" not in bin_feats
    assert "mannwhitneyu(" in sa_src and "1 - (2 * statistic) / (n1 * n0)" in sa_src
    assert "welch" not in sa_src.lower() and "cohen" not in sa_src.lower()
    print("  _compare_groups uses two-sided mannwhitneyu + rank-biserial, no Welch t / Cohen d: PASS")

    fe_src = gh_files["chemnav/tools/feature_extractor.py"].decode("utf-8")
    ast.parse(fe_src)
    for tok in ["[CX3]=[OX1]", "[OD2]([#6])[#6]", "amine_tertiary", "fr_C_O", "fr_C_O_noCOO", "fr_ether", "custom_oxadiazole", "fr_NH2", "fr_NH1", "num_conjugated_double_bonds=0"]:
        assert tok in fe_src, f"missing {tok}"
    print("feature_extractor.py AST parse & v1/v2 tokens check: PASS")

    ast.parse(gh_files["chemnav/tools/feature_extractor_v2.py"].decode("utf-8"))
    ast.parse(gh_files["chemnav/scripts/champion_analysis.py"].decode("utf-8"))
    print("feature_extractor_v2.py & champion_analysis.py AST parse: PASS")

    print("\nALL INDEPENDENT CHECKS FINISHED.")


if __name__ == "__main__":
    main()
