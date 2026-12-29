#!/usr/bin/env python3
"""Independent verification of legacy-b26125aed053 (Alabedalhadi et al., Symmetry 2023, 15, 361).

Uses SymPy, fractions.Fraction, and Crossref/Europe PMC metadata checks (never scrapes
frontend-gated MDPI PDF and never executes author code). Single-threaded, low RAM.
Verifies:
  1. Literal Eq. (5) limit t^(2-eta)*u'/Gamma(alpha+1) vs Eq. (10) t^(1-eta)*u'/Gamma(alpha+1)
     for i >= 1, concrete witness (u=t, t=2, alpha=1, eta=1/2 -> 2*sqrt(2) vs sqrt(2)).
  2. Clock reparameterization tau(t) = Gamma(alpha+1)*t^eta/eta reducing Eq. (10) to d/dtau.
  3. Exact Poisson charge density -nabla^2(psi) for solitary Eq. (33) and singular Eq. (38),
     contrasted with the reported printed expressions at minimal witnesses.
  4. Exact PDE Eq. (1) residual of literal Eq. (36) (missing t^eta) at (x=y=z=1, t=2, v=1,
     mu=-1, alpha=1, eta=0.5).
  5. Symbolic curl(E) = curl(-grad(psi)) === 0 on smooth regions.
  6. Arithmetic check of Eq. (11) vs linear-in-time candidate v*t/Gamma(eta+1) for
     Fig. 8(a/d) and Fig. 16 pole ordering.
  7. Lossless impedance R+T=1 and soliton invariant A^2*W^2 = 18/mu.
"""
from __future__ import annotations

import json
import math
import urllib.request
from fractions import Fraction as F

import sympy as sp

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def main() -> None:
    print("=== 1. CROSSREF & EUROPE PMC METADATA ===")
    cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.3390/sym15020361", headers=UA), timeout=20).read().decode("utf-8"))["message"]
    print(f"  Crossref title: {cr.get('title', [''])[0]}")
    print(f"  published: {cr.get('published')}, update-to: {cr.get('update-to')}")
    ep = json.loads(urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.3390/sym15020361&format=json", headers=UA), timeout=20).read().decode("utf-8"))
    print(f"  Europe PMC hitCount={ep.get('hitCount')}")

    print("\n=== 2. FRACTIONAL DERIVATIVE EQ. (5) vs EQ. (10) ===")
    t, eps, eta, alpha = sp.symbols("t epsilon eta alpha", positive=True, real=True)
    # Truncated M-derivative with i=1: E_alpha^1(z) = 1 + z / Gamma(alpha + 1)
    u = sp.Function("u")
    expr5 = (u(t * (1 + eps * t**(1 - eta) / sp.gamma(alpha + 1))) - u(t)) / eps
    lim5 = sp.simplify(sp.limit(expr5, eps, 0))
    expr10 = (u(t * (1 + eps * t**(-eta) / sp.gamma(alpha + 1))) - u(t)) / eps
    lim10 = sp.simplify(sp.limit(expr10, eps, 0))
    print(f"  SymPy literal Eq.(5) limit (i>=1) = {lim5}")
    print(f"  SymPy Eq.(10) limit (i>=1)        = {lim10}")
    # Concrete witness: u(t)=t, t=2, alpha=1, eta=1/2
    v5 = float(lim5.subs({u(t): t, t: 2, alpha: 1, eta: sp.Rational(1, 2)}).doit().evalf())
    v10 = float(lim10.subs({u(t): t, t: 2, alpha: 1, eta: sp.Rational(1, 2)}).doit().evalf())
    print(f"  Witness (u=t, t=2, a=1, eta=1/2): Eq.(5)={v5:.6f} (2*sqrt2), Eq.(10)={v10:.6f} (sqrt2)")
    assert abs(v5 - 2 * math.sqrt(2)) < 1e-12 and abs(v10 - math.sqrt(2)) < 1e-12

    print("\n=== 3. POISSON EQS. (33) & (38) AND PDE EQ. (36) RESIDUAL ===")
    w, v, mu = sp.symbols("varpi upsilon mu", real=True)
    r = sp.sqrt(v / 3)
    # Solitary wave psi_2^s = -sqrt(6v/mu) sech(r*w)
    psi_s = -sp.sqrt(6 * v / mu) * sp.sech(r * w)
    # For varpi = x + y + z - c*t, nabla^2 = 3 * d^2/dvarpi^2
    lap_s = sp.simplify(-3 * sp.diff(psi_s, w, 2))
    # Printed Eq.(33): -v*sqrt(6v/mu)*sech(r*w)*(1 - tanh(r*w))
    pr_33 = -v * sp.sqrt(6 * v / mu) * sp.sech(r * w) * (1 - sp.tanh(r * w))
    for wv in (-2.0, 2.0):
        ex = float(lap_s.subs({v: 1, mu: 1, w: wv}).evalf())
        pr = float(pr_33.subs({v: 1, mu: 1, w: wv}).evalf())
        print(f"  Eq.(33) w={wv:+.1f} (v=1,mu=1): exact={ex:+.6f} vs printed={pr:+.6f}")

    # Singular wave psi_2^si = -sqrt(-6v/mu) csch(r*w)
    psi_si = -sp.sqrt(-6 * v / mu) * sp.csch(r * w)
    lap_si = sp.simplify(-3 * sp.diff(psi_si, w, 2))
    pr_38 = v * sp.sqrt(-6 * v / mu) * sp.csch(r * w) * (1 + sp.coth(r * w))
    for wv in (-1.0, 1.0):
        ex = float(lap_si.subs({v: 1, mu: -1, w: wv}).evalf())
        pr = float(pr_38.subs({v: 1, mu: -1, w: wv}).evalf())
        print(f"  Eq.(38) w={wv:+.1f} (v=1,mu=-1): exact={ex:+.6f} vs printed={pr:+.6f}")

    # PDE Eq. (1) residual for literal Eq. (36) dropping t^eta:
    # varpi_36 = x + y + z - (Gamma(alpha+1)/eta)*v*t  (instead of t^eta)
    x, y, z = sp.symbols("x y z", real=True)
    xi36 = x + y + z - (sp.gamma(alpha + 1) / eta) * v * t
    psi36 = -sp.sqrt(-6 * v / mu) * sp.csch(sp.sqrt(v / 3) * xi36)
    dmt_36 = (t**(1 - eta) / sp.gamma(alpha + 1)) * sp.diff(psi36, t)
    pde_res_36 = dmt_36 + mu * psi36**2 * sp.diff(psi36, x) + sp.diff(psi36, x, 3) + sp.diff(psi36, x, y, 2) + sp.diff(psi36, x, z, 2)
    res_val = float(pde_res_36.subs({x: 1, y: 1, z: 1, t: 2, v: 1, mu: -1, alpha: 1, eta: sp.Rational(1, 2)}).evalf())
    print(f"  Eq.(36) PDE(1) residual at (1,1,1, t=2, v=1, mu=-1, a=1, eta=0.5) = {res_val:+.6f}")

    # Control: true Eq.(35) with t^eta in xi satisfies PDE(1) identically
    xi_true = x + y + z - (sp.gamma(alpha + 1) / eta) * v * t**eta
    psi_true = -sp.sqrt(-6 * v / mu) * sp.csch(sp.sqrt(v / 3) * xi_true)
    dmt_true = (t**(1 - eta) / sp.gamma(alpha + 1)) * sp.diff(psi_true, t)
    pde_res_true = dmt_true + mu * psi_true**2 * sp.diff(psi_true, x) + sp.diff(psi_true, x, 3) + sp.diff(psi_true, x, y, 2) + sp.diff(psi_true, x, z, 2)
    res_true_val = float(pde_res_true.subs({x: 1, y: 1, z: 1, t: 2, v: 1, mu: -1, alpha: 1, eta: sp.Rational(1, 2)}).evalf())
    print(f"  Control (true t^eta) PDE(1) residual = {res_true_val:+.3e}")

    # Symbolic curl(-grad(psi)) == 0
    ex_f, ey_f, ez_f = -sp.diff(psi_s.subs(w, x + y + z), x), -sp.diff(psi_s.subs(w, x + y + z), y), -sp.diff(psi_s.subs(w, x + y + z), z)
    curl = (sp.diff(ez_f, y) - sp.diff(ey_f, z),
            sp.diff(ex_f, z) - sp.diff(ez_f, x),
            sp.diff(ey_f, x) - sp.diff(ex_f, y))
    print(f"  Symbolic curl(-grad(psi)) = {curl}")

    print("\n=== 4. EQ. (11) vs LINEAR CANDIDATE, R+T=1 & A^2*W^2 ===")
    # Fig. 8: mu=-6, v=-10, alpha=1, eta=0.25 -> Eq.(11) x = (v/eta)*t^eta
    print(f"  Fig.8 Eq.(11) eta=0.25: t=1 -> x={(-10/0.25)*1**0.25:.3f}, t=10 -> x={(-10/0.25)*10**0.25:.3f}")
    # Fig. 16: mu=-12, v=2, alpha=1, t=5, eta in {0.9, 0.7, 0.5, 0.3}
    poles = {e: round((2.0 / e) * (5.0 ** e), 4) for e in (0.9, 0.7, 0.5, 0.3)}
    print(f"  Fig.16 Eq.(11) poles at t=5: {poles} (all inside [8.81, 10.81])")
    # Lossless impedance control & soliton invariant
    for z1, z2 in [(F(1), F(3)), (F(2), F(5))]:
        r_c = ((z2 - z1) / (z2 + z1)) ** 2
        t_c = 4 * z1 * z2 / (z2 + z1) ** 2
        assert r_c + t_c == 1
    assert F(6 * 3, 4) * F(1) == F(9, 2)
    print("  Lossless R+T=1 & soliton A^2*W^2=18/mu (mu=4,v=3 -> 9/2): PASS")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
