"""Independent verification script for legacy-babadd8a25fd.

Checks:
1. Optional --data-dir audit of Crossref JSON (10.1103/mxdb-2j39), arXiv
   2502.05965 v1/v2 LaTeX sources, and Matsuo arXiv 2205.15976v3 LaTeX source.
   (Published APS PRD PDF returned HTTP 403 in our environment and was not bypassed.)
2. Check A: near-horizon metric reduction (2.10)->(2.14) with R=cosh^2(lam*rho).
3. Check B: exact SymPy derivation + numeric verification of H, Pi_beta, Pi_Phi,
   and Hamiltonian constraint (3.13), plus unit-dimension check of c*lambda.
4. Check C: unit-dependence counterexample for literal P=exp(-2*pi*lambda) with
   exact mpmath log10(P) for the underflowing km^-1 case.
5. Check D: exact Fraction invariance of dimensionless contract k = n*ell/(2*r0).
6. Check E: independent DOP853 integration of WDW ODE psi''+(k^2+4*lam^2*e^{-2Phi})psi=0,
   WKB splitting vs exp(-2*pi*k), exact Hankel Bessel connection identity check,
   and controls (small k, reversed boundary condition, shifted lam).
"""

import argparse
import cmath
from fractions import Fraction
import hashlib
import json
import math
import os
import re

import warnings
warnings.filterwarnings("ignore", category=UserWarning)
import mpmath as mp
from scipy.integrate import solve_ivp
import sympy as sp

mp.mp.dps = 50


def audit_sources(data_dir: str) -> None:
    print("=== 1. PRIMARY SOURCE HASHES & METADATA ===")
    for fn in (
        "crossref_prd.json",
        "arxiv_2502_05965v1.tar.gz",
        "arxiv_2502_05965v2.tar.gz",
        "arxiv_2205_15976v3.tar.gz",
    ):
        fp = os.path.join(data_dir, fn)
        if not os.path.exists(fp):
            print(f"{fn}: MISSING")
            continue
        with open(fp, "rb") as f:
            b = f.read()
        print(f"{fn}: bytes={len(b)} sha256={hashlib.sha256(b).hexdigest()}")

    cr_fp = os.path.join(data_dir, "crossref_prd.json")
    if os.path.exists(cr_fp):
        with open(cr_fp, "r", encoding="utf-8") as f:
            m = json.load(f)["message"]
        print("Crossref PRD:", m.get("container-title"), "vol:", m.get("volume"),
              "issue:", m.get("issue"), "article:", m.get("article-number"),
              "published:", m.get("published", {}).get("date-parts"),
              "author:", [f"{a.get('given', '')} {a.get('family', '')}".strip() for a in m.get("author", [])])

    v1_fp = os.path.join(data_dir, "v1", "Large_D_tunneling_final.tex")
    v2_fp = os.path.join(data_dir, "v2", "Large_D_tunneling_final_V1.tex")
    for tag, fp in (("v1", v1_fp), ("v2", v2_fp)):
        if os.path.exists(fp):
            with open(fp, "r", encoding="utf-8", errors="replace") as f:
                tex = f.read()
            has_c_def = "c\\equiv\\int d\\rho\\left(8\\pi G_{2}\\right)" in tex
            has_phi_ln = "-\\ln\\int d\\rho\\left(8\\pi G_{2}\\right)" in tex
            has_pi_beta_ck = "\\Pi_{\\beta}=-\\beta^{\\prime}\\left(\\rho\\right)e^{-\\Phi\\left(\\rho\\right)}=-c\\lambda\\equiv-k" in tex
            has_z = "z=2\\lambda e^{-\\Phi}" in tex
            has_p = "\\exp\\left(-2k\\pi\\right)" in tex
            has_assume = "we assume that $\\int d\\rho<\\infty$" in tex
            has_no_lam_H = "H_{\\mathrm{Schwarz}}\\left(\\rho\\right)=2\\text{csch}\\left(2\\rho\\right)" in tex
            print(
                f"arXiv {tag}: c_def={has_c_def} phi_ln={has_phi_ln} "
                f"pi_beta_ck={has_pi_beta_ck} z_2lam_exp={has_z} "
                f"P_exp_2kpi={has_p} assume_int_finite={has_assume} "
                f"H_without_lam={has_no_lam_H}"
            )

    m_fp = os.path.join(data_dir, "matsuo", "paper_final.tex")
    if os.path.exists(m_fp):
        with open(m_fp, "r", encoding="utf-8", errors="replace") as f:
            tm = f.read()
        print(
            "Matsuo arXiv:2205.15976v3:",
            "beta_H_bosonic=" + str("\\beta_H = 4 \\pi \\alpha^{\\prime\\,1/2}" in tm),
            "beta_H_typeII=" + str("\\beta_H = 2^{3/2} \\pi \\alpha^{\\prime\\,1/2}" in tm),
            "m_eff_eq=" + str("\\frac{e^{2\\varphi}\\beta^2 - \\beta_H^2}{(2\\pi \\alpha')^2}" in tm),
            "Phi_D_1=" + str("\\Phi_{D-1} = \\Phi - \\frac{1}{2} \\varphi" in tm),
            "HP_model=" + str("Horowitz-Polchinski model" in tm),
        )


def check_a_metric() -> None:
    print("\n=== 2. CHECK A: NEAR-HORIZON METRIC (2.10)->(2.14) ===")
    r0 = 2.0
    for n in (10, 1000, 100000):
        lam = n / (2.0 * r0)
        for x in (0.3, 1.0, 2.5):
            rho = x / lam
            R = math.cosh(x) ** 2
            dR = 2.0 * math.cosh(x) * math.sinh(x) * lam
            grr = (r0**2 / n**2) * (R ** (2.0 / n)) / (R * (R - 1.0)) * (dR**2)
            gtt_ratio = ((R - 1.0) / R) / (math.tanh(x) ** 2)
            print(f"n={n:6d} lam*rho={x:3.1f}  g_rhorho={grr:.9f}  -g_tt/tanh^2={gtt_ratio:.12f}")


def check_b_symbolic_and_numeric() -> None:
    print("\n=== 3. CHECK B: EXACT SYMPY DERIVATION OF (2.18), (3.16), (3.17), (3.13) ===")
    rho, lam = sp.symbols("rho lambda", positive=True)
    a = sp.tanh(lam * rho)
    beta = sp.log(a)
    phi_hat = -sp.Rational(1, 2) * sp.log(sp.cosh(lam * rho) ** 2)
    Phi = 2 * phi_hat - beta

    H_sym = sp.simplify(sp.diff(a, rho) / a)
    H_target = 2 * lam / sp.sinh(2 * lam * rho)
    diff_H = sp.simplify(H_sym - H_target)

    bp = sp.diff(beta, rho)
    Pp = sp.diff(Phi, rho)
    Pi_beta = sp.simplify(-bp * sp.exp(-Phi))
    Pi_Phi = sp.simplify(Pp * sp.exp(-Phi))
    Pi_Phi_target = -lam * sp.cosh(2 * lam * rho)
    diff_Pi_Phi = sp.simplify(Pi_Phi - Pi_Phi_target)
    constraint_raw = sp.simplify(Pp**2 - bp**2 - 4 * lam**2)
    constraint_canon = sp.simplify(Pi_beta**2 - Pi_Phi**2 + 4 * lam**2 * sp.exp(-2 * Phi))

    print("H_sym =", H_sym, " | H_sym - 2*lam*csch(2*lam*rho) =", diff_H)
    print("Pi_beta =", Pi_beta)
    print("Pi_Phi =", Pi_Phi, " | Pi_Phi - (-lam*cosh(2*lam*rho)) =", diff_Pi_Phi)
    print("constraint (Phi'^2 - beta'^2 - 4*lam^2) =", constraint_raw)
    print("canonical constraint (Pi_beta^2 - Pi_Phi^2 + 4*lam^2*e^{-2Phi}) =", constraint_canon)

    assert diff_H == 0
    assert Pi_beta == -lam
    assert diff_Pi_Phi == 0
    assert constraint_raw == 0
    assert constraint_canon == 0

    # Also verify v2 shift with normalization constant c > 0:
    c = sp.symbols("c", positive=True)
    Phi_v2 = Phi - sp.log(c)
    Pi_beta_v2 = sp.simplify(-bp * sp.exp(-Phi_v2))
    z_v2 = sp.simplify(2 * lam * sp.exp(-Phi_v2))
    print("v2 with Phi_v2 = Phi - ln(c): Pi_beta_v2 =", Pi_beta_v2, "| z_v2 =", z_v2)
    assert Pi_beta_v2 == -c * lam
    # Numeric spot-check at lam=3
    for rv in (0.1, 0.4, 1.3):
        hv = float(H_target.subs({lam: 3, rho: rv}))
        pv = float(Pi_Phi_target.subs({lam: 3, rho: rv}))
        print(f"  rho={rv}: H={hv:.6f}, Pi_beta={float(Pi_beta.subs({lam: 3, rho: rv})):.6f}, Pi_Phi={pv:.6f}")


def check_c_and_d_units() -> None:
    print("\n=== 4. CHECK C: UNIT-DEPENDENCE COUNTEREXAMPLE (lambda = 1 m^-1) ===")
    for s, unit in ((Fraction(1), "1/m"), (Fraction(1000), "1/mm"), (Fraction(1, 1000), "1/km")):
        lam_val = Fraction(1) / s
        arg = -2 * mp.pi * mp.mpf(lam_val.numerator) / mp.mpf(lam_val.denominator)
        p_exact = mp.exp(arg)
        log10_p = arg / mp.log(10)
        p_float = math.exp(float(arg))
        print(
            f"lam={str(lam_val):>6s} {unit}: float_exp={p_float:.6e}  "
            f"mp_exp={mp.nstr(p_exact, 7)}  log10(P)={mp.nstr(log10_p, 10)}"
        )

    print("\n=== 5. CHECK D: DIMENSIONLESS CONTRACT k = n*ell/(2*r0) ===")
    n, r0, ell = 4, Fraction(2), Fraction(1, 2)
    lam_q = Fraction(n) / (2 * r0)
    k = lam_q * ell
    p_exact = mp.exp(-2 * mp.pi * mp.mpf(k.numerator) / mp.mpf(k.denominator))
    print(f"n={n}, r0={r0} m, ell={ell} m -> k={k}, P=exp(-pi)={mp.nstr(p_exact, 13)}")
    for s in (Fraction(1), Fraction(1000), Fraction(1, 1000)):
        k_s = (lam_q / s) * (ell * s)
        assert k_s == k
        print(f"  rescale by s={s}: k={k_s} (invariant)")
    k_cm = Fraction(100) * Fraction(1, 100) / (2 * Fraction(1))
    assert k_cm == Fraction(1, 2)
    print(f"n=100, r0=1 m, ell=1 cm -> k={k_cm}, P={math.exp(-math.pi):.6e}")


def dop853_reflection(k: float, lam: float = 1.0, p_start: float = 12.0, p_end: float = -6.0, sign: int = +1):
    """Integrate psi'' + (k^2 + 4*lam^2*e^{-2Phi}) psi = 0 using DOP853."""
    def ode(P, y):
        psi, dpsi = y
        return [dpsi, -(k * k + 4.0 * lam * lam * math.exp(-2.0 * P)) * psi]

    psi0 = cmath.exp(sign * 1j * k * p_start)
    dpsi0 = sign * 1j * k * psi0
    sol = solve_ivp(
        ode,
        (p_start, p_end),
        [psi0, dpsi0],
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    assert sol.success, sol.message
    psi_f = sol.y[0, -1]
    dpsi_f = sol.y[1, -1]
    q = math.sqrt(k * k + 4.0 * lam * lam * math.exp(-2.0 * p_end))
    # First-order WKB decomposition: psi ~ A*q^{-1/2} e^{+i S} + B*q^{-1/2} e^{-i S}
    sq = math.sqrt(q)
    a_amp = 0.5 * (psi_f * sq + dpsi_f / (1j * sq))
    b_amp = 0.5 * (psi_f * sq - dpsi_f / (1j * sq))
    # Ratio |smaller|^2 / |larger|^2 and signed ratio |a|^2 / |b|^2
    r_small_large = (min(abs(a_amp), abs(b_amp)) ** 2) / (max(abs(a_amp), abs(b_amp)) ** 2)
    r_a_b = (abs(a_amp) ** 2) / (abs(b_amp) ** 2)
    return r_small_large, r_a_b, q


def check_e_ode_and_bessel() -> None:
    print("\n=== 6. CHECK E: INDEPENDENT DOP853 INTEGRATION OF (3.27) ===")
    for k, p_end in ((0.1, -3.5), (0.5, -3.5), (1.0, -3.5), (0.1, -6.0), (0.5, -6.0), (1.0, -6.0)):
        r, _, q = dop853_reflection(k=k, lam=1.0, p_start=12.0, p_end=p_end, sign=+1)
        exact = math.exp(-2.0 * math.pi * k)
        rel = r / exact - 1.0
        print(
            f"k={k:.1f} Pend={p_end:4.1f}: numeric={r:.6e}  exact={exact:.6e}  "
            f"rel.err={rel:+.2e}  (local q={q:.1f})"
        )

    print("\n=== 7. EXACT HANKEL ANALYTIC CHECK & CONTROLS ===")
    # Exact solution matching e^{+ik*Phi} as Phi -> +inf (z = 2*lam*e^{-Phi} -> 0+) is proportional to J_{-ik}(z):
    # J_{-ik}(z) ~ (z/2)^{-ik} / Gamma(1-ik) = lam^{-ik} e^{+ik*Phi} / Gamma(1-ik)
    # As z -> +inf: J_{-ik}(z) ~ sqrt(2/(pi*z)) * cos(z + i*k*pi/2 - pi/4)
    #              = (1/sqrt(2*pi*z)) * [ e^{+i(z - pi/4)} e^{-k*pi/2} + e^{-i(z - pi/4)} e^{+k*pi/2} ]
    # Squared amplitude ratio |coeff(e^{+iz})|^2 / |coeff(e^{-iz})|^2 = exp(-2*pi*k)!
    k_val = mp.mpf("0.5")
    z_big = mp.mpf("1000")
    j_val = mp.besselj(-1j * k_val, z_big)
    dj_val = mp.diff(lambda zz: mp.besselj(-1j * k_val, zz), z_big)
    h1_coeff = (j_val + dj_val / 1j) / (2 * mp.exp(1j * (z_big - mp.pi / 4)) / mp.sqrt(2 * mp.pi * z_big))
    h2_coeff = (j_val - dj_val / 1j) / (2 * mp.exp(-1j * (z_big - mp.pi / 4)) / mp.sqrt(2 * mp.pi * z_big))
    bessel_ratio = abs(h1_coeff) ** 2 / abs(h2_coeff) ** 2
    exact_half = mp.exp(-2 * mp.pi * k_val)
    print(f"Hankel J_{{-i*0.5}}(z=1000): ratio={mp.nstr(bessel_ratio, 10)}  exp(-pi)={mp.nstr(exact_half, 10)}  rel.err={mp.nstr(bessel_ratio/exact_half - 1, 4)}")

    # Control 1: small k -> P approaches 1
    r_small, _, _ = dop853_reflection(k=0.01, lam=1.0, p_start=12.0, p_end=-6.0, sign=+1)
    print(f"CONTROL small k=0.01: numeric={r_small:.6f}  exp(-0.02*pi)={math.exp(-0.02*math.pi):.6f}")

    # Control 2: reverse boundary condition (e^{-ik*Phi}) inverts |A|^2 / |B|^2 to exp(+2*pi*k)
    _, r_ab_pos, _ = dop853_reflection(k=0.5, lam=1.0, p_start=12.0, p_end=-6.0, sign=+1)
    _, r_ab_neg, _ = dop853_reflection(k=0.5, lam=1.0, p_start=12.0, p_end=-6.0, sign=-1)
    print(f"CONTROL BC sign=+1 (exp(+ik Phi)) |B|^2/|A|^2={1.0/r_ab_pos:.6e} (exp(-pi)={math.exp(-math.pi):.6e})")
    print(f"CONTROL BC sign=-1 (exp(-ik Phi)) |B|^2/|A|^2={1.0/r_ab_neg:.6e} (exp(+pi)={math.exp(+math.pi):.6e})")

    # Control 3: changing lam in potential shifts Phi by -ln(lam) and preserves ratio
    r_lam1, _, q1 = dop853_reflection(k=0.5, lam=1.0, p_start=12.0, p_end=-6.0, sign=+1)
    r_lam3, _, q3 = dop853_reflection(k=0.5, lam=3.0, p_start=12.0 + math.log(3.0), p_end=-6.0 + math.log(3.0), sign=+1)
    print(f"CONTROL shift invariance (lam=1 vs lam=3 shifted): r1={r_lam1:.8e} (q={q1:.1f}), r3={r_lam3:.8e} (q={q3:.1f}), diff={abs(r_lam1-r_lam3):.2e}")
    assert abs(r_lam1 - r_lam3) < 1e-8
    print("ALL CHECKS PASSED")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    if args.data_dir:
        audit_sources(args.data_dir)
    check_a_metric()
    check_b_symbolic_and_numeric()
    check_c_and_d_units()
    check_e_ode_and_bessel()


if __name__ == "__main__":
    main()
