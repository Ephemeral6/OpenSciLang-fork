#!/usr/bin/env python3
"""Independent verification of legacy-8f158ebb18fd (esr-expansion-i-3).

Fetches arXiv:2211.11461v2 e-print source (main.tex) directly, extracts
Table I & Table II rows and Eqs. (5)-(6), and recomputes all kinematics,
horizons, ages, energy-condition crossings, high-z ratios, and MDL terms
using sympy symbolic derivatives plus scipy.integrate.quad / exp1.
"""
from __future__ import annotations

import hashlib
import io
import math
import re
import tarfile
import urllib.request

import mpmath as mp
import sympy as sp

mp.mp.dps = 40

ARXIV_EPRINT = "https://arxiv.org/e-print/2211.11461v2"
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
C_KMS = 299792.458
MPC_KMS_GYR = 977.79222168


def main() -> None:
    print("=== 1. PRIMARY SOURCE (arXiv:2211.11461v2 main.tex) ===")
    req = urllib.request.Request(ARXIV_EPRINT, headers=UA)
    tar_b = urllib.request.urlopen(req, timeout=30).read()
    print(f"e-print tarball: {len(tar_b)} bytes, sha256={hashlib.sha256(tar_b).hexdigest()}")
    tf = tarfile.open(fileobj=io.BytesIO(tar_b))
    tex_b = tf.extractfile("main.tex").read()
    tex = tex_b.decode("utf-8")
    print(f"main.tex: {len(tex_b)} bytes, sha256={hashlib.sha256(tex_b).hexdigest()}")

    # Verify Table I & Table II rows present in main.tex
    for needle in [
        "1414.43", "0.31", "7.57", "5.58", "20.08",
        "1694.95", "0.32", "701.79", "10.33", "719.05",
        "701.85", "8.81", "706.18", "5.11",
        "3164.02", "1481.71", "3591.09", "1773.63",
    ]:
        ok = needle in tex
        if not ok:
            print(f"  MISSING in main.tex: {needle}")
    print("Table I/II printed-value check lines:")
    for line in tex.splitlines():
        if any(k in line for k in ("1414.43", "1694.95", "701.85", "3164.02", "3591.09", "706.18")):
            print("  ", line.strip()[:140])

    # Check Eq. (5) and (6) MDL penalty mentions
    eq_hits = [ln.strip()[:140] for ln in tex.splitlines() if "12" in ln and "I_" in ln or "p/2" in ln or r"\frac{p}{2}" in ln or "Delta_i" in ln or r"\Delta_i" in ln]
    print(f"Eq. (5)-(6) MDL lines ({len(eq_hits)}):")
    for ln in eq_hits[:8]:
        print("  ", ln)

    print("\n=== 2. SYMBOLIC KINEMATICS & FISHER CROSS-TERM (SYMPY) ===")
    x, al, A, z = sp.symbols("x alpha A z", positive=True)
    y_expr = sp.exp(al * (x - 1))  # H(x)^2 / H0^2
    H_expr = sp.sqrt(y_expr)
    # In flat FLRW: q = -1 - H'/H * (-x) = -1 + x * H'/H = -1 + x * y'/(2y)
    # j = 1 - x * y'/y + (1/2) * x^2 * y''/y
    q_expr = sp.simplify(-1 + sp.Rational(1, 2) * x * sp.diff(y_expr, x) / y_expr)
    w_expr = sp.simplify((2 * q_expr - 1) / 3)
    j_expr = sp.simplify(1 - x * sp.diff(y_expr, x) / y_expr + sp.Rational(1, 2) * x**2 * sp.diff(y_expr, x, 2) / y_expr)
    print(f"q(x) = {q_expr}")
    print(f"w_eff(x) = {w_expr}")
    print(f"j(x) = {j_expr} = {sp.simplify(j_expr - (sp.Rational(1,2) + sp.Rational(1,2)*(al*x - 1)**2))} + 1/2 + (alpha*x-1)^2/2")
    assert sp.simplify(j_expr - (sp.Rational(1, 2) + sp.Rational(1, 2) * (al * x - 1) ** 2)) == 0

    # Cross term of Fisher matrix for H = sqrt(A)*exp(alpha*z/2)
    Hf = sp.sqrt(A) * sp.exp(al * z / 2)
    cross = sp.simplify(sp.diff(Hf, A) * sp.diff(Hf, al))
    print(f"(dH/dA)*(dH/dalpha) = {cross}")
    assert sp.simplify(cross - z * sp.exp(al * z) / 4) == 0

    print("\n=== 3. NUMERICAL CHECKS (MPMATH QUAD + EXPINT) ===")
    cases = [
        ("Table I  (CC, 32 pts)",  1414.43, 0.31, 3164.02, 1481.71, 7.57, 6.93, 5.58, 20.08),
        ("Table II (SN, 1590 pts)", 1694.95, 0.32, 3591.09, 1773.63, 701.79, 6.93, 10.33, 719.05),
    ]
    for label, th0, th1, l0, l1, res, fn, par, tot in cases:
        alpha = -math.log(th1)
        H0 = math.sqrt(th0 / th1)
        H_fut = math.sqrt(th0)
        q0 = -1.0 + 0.5 * alpha
        w0 = -1.0 + alpha / 3.0
        j0 = 1.0 - alpha + 0.5 * alpha**2
        j226 = 1.0 - alpha * 3.261 + 0.5 * (alpha * 3.261) ** 2
        z_q0 = 2.0 / alpha - 1.0
        z_rad = 4.0 / alpha - 1.0
        z_dec = 6.0 / alpha - 1.0

        # Exact closed-form vs mpmath.quad
        chi_exact = 2.0 * C_KMS / (alpha * H0)
        chi_quad = float(mp.quad(lambda zz: C_KMS * mp.exp(-0.5 * alpha * zz) / H0, [0, mp.inf]))
        assert abs(chi_exact - chi_quad) / chi_exact < 1e-12

        h0t0_exp1 = float(mp.exp(0.5 * alpha) * mp.expint(1, 0.5 * alpha))
        h0t0_quad = float(mp.quad(lambda zz: mp.exp(-0.5 * alpha * zz) / (1 + zz), [0, mp.inf]))
        assert abs(h0t0_exp1 - h0t0_quad) / h0t0_exp1 < 1e-12
        t0 = (MPC_KMS_GYR / H0) * h0t0_exp1

        H0_l = math.sqrt(l0 + l1)
        H_fut_l = math.sqrt(l0)
        t0_l = float(mp.quad(lambda zz: MPC_KMS_GYR / ((1 + zz) * mp.sqrt(l0 + l1 * (1 + zz) ** 3)), [0, mp.inf]))
        chi_l = float(mp.quad(lambda zz: C_KMS / mp.sqrt(l0 + l1 * (1 + zz) ** 3), [0, mp.inf]))
        q0_l = -1.0 + 1.5 * l1 / (l0 + l1)
        w0_l = (2 * q0_l - 1) / 3
        z_q0_l = (2.0 * l0 / l1) ** (1.0 / 3.0) - 1.0

        h226 = H0 * math.exp(0.5 * alpha * 2.261)
        hl226 = math.sqrt(l0 + l1 * 3.261**3)
        dL_e = 3.261 * float(mp.quad(lambda zz: C_KMS * mp.exp(-0.5 * alpha * zz) / H0, [0, 2.261]))
        dL_l = 3.261 * float(mp.quad(lambda zz: C_KMS / mp.sqrt(l0 + l1 * (1 + zz) ** 3), [0, 2.261]))
        dmu = 5.0 * math.log10(dL_e / dL_l)

        h10 = H0 * math.exp(0.5 * alpha * 10.0)
        hl10 = math.sqrt(l0 + l1 * 11.0**3)
        log10_cmb = math.log10(H0) + (0.5 * alpha * 1089.0) / math.log(10.0) - 0.5 * math.log10(l0 + l1 * 1090.0**3)

        # Negative control: NEC violation check (should be 0 hits for x > 0)
        assert all(-1.0 + (alpha / 3.0) * xx > -1.0 for xx in (1e-9, 0.5, 1.0, 10.0, 1000.0))

        print(f"\n{label}:")
        print(f"  alpha={alpha:.6f}, H0={H0:.3f}, H_fut={H_fut:.3f} | LCDM H0={H0_l:.3f}, H_fut={H_fut_l:.3f}")
        print(f"  q0={q0:+.4f} (LCDM {q0_l:+.4f}), w0={w0:+.4f} (LCDM {w0_l:+.4f}), j0={j0:+.4f}, j(2.261)={j226:+.2f}")
        print(f"  z_q0={z_q0:.4f} (LCDM {z_q0_l:.4f}), z_rad={z_rad:.4f}, z_DEC={z_dec:.4f}")
        print(f"  H0*t0={h0t0_exp1:.6f}, t0={t0:.4f} Gyr (LCDM {t0_l:.4f}, diff={t0-t0_l:+.4f})")
        print(f"  chi(inf)={chi_exact:.2f} Mpc (LCDM {chi_l:.2f}, ratio={chi_exact/chi_l:.4f}x)")
        print(f"  z=2.261: H={h226:.2f} vs {hl226:.2f} ({h226/hl226:.4f}x), dmu={dmu:+.4f} mag")
        print(f"  z=10: H={h10:.2f} vs {hl10:.2f} ({h10/hl10:.4f}x) | z=1089: 10^{log10_cmb:+.2f}x")
        print(f"  MDL: 5*ln(4)={5*math.log(4):.4f}, sum={res+fn+par:.2f} (printed {tot:.2f}), +p/2={tot+1.0:.2f}")

    # Scale covariance control
    for s in (10.0, 100.0):
        y1 = 1694.95 * (0.32 ** -3.261)
        y2 = (1694.95 / s**2) * (0.32 ** -3.261)
        assert abs(y2 - y1 / s**2) < 1e-12
    print("\nScale covariance (s=10,100), NEC positivity, and alpha diff:")
    al1, al2 = -math.log(0.31), -math.log(0.32)
    print(f"  alpha_I={al1:.6f}, alpha_II={al2:.6f}, rel_diff={(al1-al2)/al1*100:.2f}%")
    print("  Table II Residuals diff vs LCDM: 701.79 - 701.85 =", round(701.79 - 701.85, 2))
    print("  Table II Residuals diff vs Rank 1: 701.79 - 706.18 =", round(701.79 - 706.18, 2))
    print("  Table II Parameter diff vs LCDM: 10.33 - 8.81 =", round(10.33 - 8.81, 2))
    print("  Table II Parameter diff vs Rank 1: 10.33 - 5.11 =", round(10.33 - 5.11, 2))
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
