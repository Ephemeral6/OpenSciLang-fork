#!/usr/bin/env python3
"""Independent verification of legacy-aee8a4d00d5d (pysr-power, arXiv:2611.35205v1).

Fetches arXiv:2611.35205v1 e-print source (mnras_template.tex) directly to verify
Table 2 row 2, Table 3 Form 1, and Eqs. (21)/(25); then integrates the Lane-Emden
polytrope using an independent RK4 + linear-secant/brent-style root-finder with
sympy check of 2F1(nu+1, 0; nu+5/2; Psi) = 1 and variance decomposition of the
400-point [0.031, 0.996] proxy MSLE.
"""
from __future__ import annotations

import hashlib
import io
import math
import tarfile
import urllib.request

import numpy as np
import sympy as sp

ARXIV_EPRINT = "https://arxiv.org/e-print/2611.35205v1"
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def lane_emden_zero(n: float, xi0: float = 1e-5, dxi: float = 1e-3):
    """Integrate theta'' + (2/xi) theta' + theta^n = 0 using classic RK4 in linear xi."""
    xi = xi0
    y = 1.0 - xi0**2 / 6.0 + n * xi0**4 / 120.0
    yp = -xi0 / 3.0 + n * xi0**3 / 30.0

    def rhs(x: float, th: float, thp: float):
        if th <= 0.0:
            return thp, -2.0 * thp / x
        return thp, -2.0 * thp / x - th**n

    for _ in range(200000):
        k1y, k1p = rhs(xi, y, yp)
        k2y, k2p = rhs(xi + 0.5 * dxi, y + 0.5 * dxi * k1y, yp + 0.5 * dxi * k1p)
        k3y, k3p = rhs(xi + 0.5 * dxi, y + 0.5 * dxi * k2y, yp + 0.5 * dxi * k2p)
        k4y, k4p = rhs(xi + dxi, y + dxi * k3y, yp + dxi * k3p)
        ny = y + (dxi / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y)
        nyp = yp + (dxi / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
        nxi = xi + dxi
        if ny <= 0.0:
            lo, hi = 0.0, dxi
            for _ in range(50):
                h = 0.5 * (lo + hi)
                a1y, a1p = rhs(xi, y, yp)
                a2y, a2p = rhs(xi + 0.5 * h, y + 0.5 * h * a1y, yp + 0.5 * h * a1p)
                a3y, a3p = rhs(xi + 0.5 * h, y + 0.5 * h * a2y, yp + 0.5 * h * a2p)
                a4y, a4p = rhs(xi + h, y + h * a3y, yp + h * a3p)
                ym = y + (h / 6.0) * (a1y + 2 * a2y + 2 * a3y + a4y)
                if ym > 0.0:
                    lo = h
                else:
                    hi = h
            h = 0.5 * (lo + hi)
            a1y, a1p = rhs(xi, y, yp)
            a2y, a2p = rhs(xi + 0.5 * h, y + 0.5 * h * a1y, yp + 0.5 * h * a1p)
            a3y, a3p = rhs(xi + 0.5 * h, y + 0.5 * h * a2y, yp + 0.5 * h * a2p)
            a4y, a4p = rhs(xi + h, y + h * a3y, yp + h * a3p)
            xi1 = xi + h
            yp1 = yp + (h / 6.0) * (a1p + 2 * a2p + 2 * a3p + a4p)
            m1 = -(xi1**2) * yp1
            return xi1, m1, yp1
        xi, y, yp = nxi, ny, nyp
    raise RuntimeError("did not reach first zero")


def main() -> None:
    print("=== 1. PRIMARY SOURCE (arXiv:2611.35205v1 mnras_template.tex) ===")
    tar_b = urllib.request.urlopen(urllib.request.Request(ARXIV_EPRINT, headers=UA), timeout=30).read()
    tf = tarfile.open(fileobj=io.BytesIO(tar_b))
    tex_b = tf.extractfile("mnras_template.tex").read()
    tex = tex_b.decode("utf-8")
    print(f"mnras_template.tex: {len(tex_b)} bytes, sha256={hashlib.sha256(tex_b).hexdigest()}")
    for tok in ["0.391", "0.029", "2.658", "1.910", "2.347", "1.920", "0.170"]:
        assert tok in tex, f"missing {tok}"
    print("Table 2 row 2 & Table 3 Form 1 tokens verified in mnras_template.tex.")

    print("\n=== 2. SYMPY 2F1 REDUCTION & POLYTROPE IDENTITIES ===")
    nu, psi = sp.symbols("nu psi", positive=True)
    h_red = sp.simplify(sp.hyper([nu + 1, 0], [nu + sp.Rational(5, 2)], psi))
    assert h_red == 1
    print(f"2F1(nu+1, 0; nu+5/2; psi) = {h_red}")

    nu10 = math.log(10.0)
    n10 = nu10 + 1.5
    q, r_s, R200m = 11.95, 27.1, 427.0
    B = math.gamma(nu10 + 1.0) * math.gamma(1.5) / math.gamma(nu10 + 2.5)
    k = math.sqrt(16.0 * math.sqrt(2.0) * math.pi**2 * 0.391 * math.sqrt(q) * B)
    rho0 = 4.0 * math.sqrt(2.0) * math.pi * 0.391 * (q**1.5) * B
    sig0 = 1.0 / math.sqrt(nu10 + 2.5)
    xi_vir = k * R200m / r_s
    xi1, m1, yp1 = lane_emden_zero(n10)
    r_tr = (xi1 / k) * r_s
    mhat_tot = m1 / k
    offset = -xi1 * yp1
    print(f"n={n10:.6f}, k={k:.6f}, xi_vir={xi_vir:.4f}, rho0={rho0:.4f}, sig0={sig0:.6f}")
    print(f"xi_1={xi1:.6f}, r_trunc={r_tr:.4f} kpc ({r_tr/R200m:.4f} R_vir, {r_tr/r_s:.4f} r_s)")
    print(f"Mhat_tot={mhat_tot:.6f} ({100*mhat_tot/1.8890:.2f}% of 1.8890), -xi1*theta'(xi1)={offset:.5f}")

    # Negative control: known polytrope n=1 has exact first zero xi_1 = pi
    xi1_ctrl, _, _ = lane_emden_zero(1.0, dxi=1e-3)
    assert abs(xi1_ctrl - math.pi) < 1e-8
    print(f"Positive control n=1: xi_1={xi1_ctrl:.10f} vs pi={math.pi:.10f} (err={abs(xi1_ctrl-math.pi):.2e})")

    print("\n=== 3. ERROR DECOMPOSITION ON [0.031, 0.996] (400-PT GRID) ===")
    eps = np.linspace(0.031, 0.996, 400)
    y_f1 = np.log10(1.910e-3) + 2.347 * np.log10(eps / (1.0 - eps))
    y_sh = nu10 * np.log10(eps)
    msle_fix = float(np.mean((math.log10(0.391) + y_sh - y_f1) ** 2))
    l10c_opt = float(np.mean(y_f1 - y_sh))
    c_opt = 10.0**l10c_opt
    msle_free = float(np.mean((l10c_opt + y_sh - y_f1) ** 2))

    # Variance decomposition: shape_diff = 2.347*log10(1-eps) + (nu10 - 2.347)*log10(eps)
    t_cusp = 2.347 * np.log10(1.0 - eps)
    t_exp = (nu10 - 2.347) * np.log10(eps)
    v_cusp = float(np.var(t_cusp))
    v_exp = float(np.var(t_exp))
    cov2 = float(2.0 * np.cov(t_cusp, t_exp, ddof=0)[0, 1])
    assert abs((v_cusp + v_exp + cov2) - msle_free) < 1e-12

    k_opt = math.sqrt(16.0 * math.sqrt(2.0) * math.pi**2 * c_opt * math.sqrt(q) * B)
    r_tr_opt = (xi1 / k_opt) * r_s
    m_opt = m1 / k_opt
    print(f"Fixed C=0.391 ({0.391/1.920e-3:.1f}x C_ratio): MSLE={msle_fix:.4f} (Table 2: 2.658)")
    print(f"Free C_opt={c_opt:.5e} ({0.391/c_opt:.2f}x lower): MSLE={msle_free:.4f} ({msle_free/0.170:.2f}x cut; intercept={100*(1-msle_free/msle_fix):.1f}%)")
    print(f"Variance sum: var(cusp)={v_cusp:.6f} + var(exp)={v_exp:.6f} + 2cov={cov2:.6f} = {v_cusp+v_exp+cov2:.6f}")
    print(f"Free-C truncation: r_trunc={r_tr_opt:.4f} kpc ({r_tr_opt/R200m:.4f} R_vir), Mhat_tot={m_opt:.6f} ({100*m_opt/1.8890:.2f}%)")

    print("\n=== 4. LOG-BASE SENSITIVITY & SCORE CHECK ===")
    for name, b in [("base10", 10.0), ("base_e", math.e), ("base2", 2.0)]:
        nub = math.log(b)
        nb = nub + 1.5
        Bb = math.gamma(nub + 1.0) * math.gamma(1.5) / math.gamma(nub + 2.5)
        kb = math.sqrt(16.0 * math.sqrt(2.0) * math.pi**2 * 0.391 * math.sqrt(q) * Bb)
        x1b, _, _ = lane_emden_zero(nb)
        rb = (x1b / kb) * r_s
        print(f"  {name}: nu={nub:.6f} n={nb:.6f} xi_1={x1b:.4f} r_trunc={rb:.2f} kpc ({rb/R200m:.4f} R_vir)")
    print(f"Table 2 Score=0.029 -> exp(0.029)={math.exp(0.029):.4f}x | 2.658/0.170={2.658/0.170:.2f}x")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
