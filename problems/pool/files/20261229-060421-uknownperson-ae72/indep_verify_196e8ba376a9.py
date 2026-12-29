#!/usr/bin/env python3
"""Independent verification of legacy-196e8ba376a9 (hsc-halo-rank-21, arXiv:2601.05203v1).

Live-fetches arXiv:2601.05203v1 e-print LaTeX source to verify Eq. (19), Table 1 footnote 2,
Eqs. (26)-(28), Table 3 rank 21 numbers, and Section 5.2 wording, and uses SymPy +
fractions.Fraction + mpmath/pure Python to verify:
  1. Logarithmic divergence of Sigma_{1/r}(R, r_max) = 2*arsinh(sqrt((r_max/R)^2 - 1)),
     vs exact Cromer ESD floor DeltaSigma_{A/r}(R) == A for all R > 0.
  2. Exact enclosed mass M(r) of A/r + B*r*exp(-lam*r) via SymPy integrate + Taylor series
     at lam -> 0 (removable singularity: 2*pi*A*r^2 + pi*B*r^4 - 4/5*pi*B*lam*r^5 + 1/3*pi*B*lam^2*r^6).
  3. Exact negative-density threshold for B < 0, lam > 0: |B|_crit = e^2 * lam^2 / 4 at r = 2/lam.
  4. Numerical checks at representative cluster params (A=1, B=2000, lam=3.0), NFW and Rank 6
     controls, and B >= 0 cosmological floor r_200(z=0) >= 0.055152 Mpc (h=0.7) vs B < 0 sharpness.
  5. Exact Table 3 Rank 21 Fraction sums (623.64 + 217.88 + 17.92 = 859.44; Katz 861.12; 10*ln 6)
     and probability ratios exp(-18.44), exp(+45.26).
Single-threaded, low RAM. Never executes external code.
"""
from __future__ import annotations

import io
import math
import tarfile
import urllib.request
from fractions import Fraction as F

import sympy as sp

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def main() -> None:
    print("=== 1. ARXIV:2601.05203v1 E-PRINT SOURCE CHECK ===")
    raw = urllib.request.urlopen(urllib.request.Request("https://arxiv.org/e-print/2601.05203v1", headers=UA), timeout=45).read()
    tf = tarfile.open(fileobj=io.BytesIO(raw), mode="r:*")
    tex_files = [m.name for m in tf.getmembers() if m.name.endswith(".tex")]
    tex = "".join(tf.extractfile(n).read().decode("utf-8", errors="ignore") for n in tex_files)
    print(f"  tex files: {tex_files}, total chars: {len(tex):,}")
    for tok in ["623.64", "217.88", "17.92", "19.60", "859.44", "861.12", "573.32", "1740.63", "rapid exponential decay", "149"]:
        print(f"  token {tok!r:26s}: count={tex.count(tok)}")

    print("\n=== 2. SYMPY PROOFS: SIGMA, CROMER ESD, M(r), LAMBDA->0, THRESHOLD ===")
    r, R, A, B, lam = sp.symbols("r R A B lambda", positive=True, real=True)
    rho = A / r + B * r * sp.exp(-lam * r)
    m_sym = sp.simplify(4 * sp.pi * sp.integrate(r**2 * rho, (r, 0, R)))
    m_series = sp.series(m_sym, lam, 0, 3).removeO()
    print(f"  M(R) = {m_sym}")
    print(f"  M(R) Taylor at lam->0 = {sp.expand(m_series)}")
    # Check exact value at A=1, B=2000, R=2, lam=0 vs lam=0.01
    m_lim = float((2 * sp.pi * A * R**2 + sp.pi * B * R**4).subs({A: 1, B: 2000, R: 2}).evalf())
    m_001 = float(m_sym.subs({A: 1, B: 2000, R: 2, lam: sp.Rational(1, 100)}).evalf())
    m_t2 = float(m_series.subs({A: 1, B: 2000, R: 2, lam: sp.Rational(1, 100)}).evalf())
    print(f"  At A=1,B=2000,r=2: lim={m_lim:.6f}, M(lam=0.01)={m_001:.6f}, Taylor2={m_t2:.6f}")

    # Negative-density threshold: min of r * rho(r) = A - |B| r^2 exp(-lam*r)
    b_abs = sp.symbols("B_abs", positive=True, real=True)
    g = A - b_abs * r**2 * sp.exp(-lam * r)
    crit_r = sp.solve(sp.diff(g, r), r)
    g_min = sp.simplify(g.subs(r, 2 / lam))
    b_crit_sym = sp.solve(g_min, b_abs)[0]
    print(f"  d(r*rho)/dr = 0 at r = {crit_r}; min(r*rho) = {g_min}; |B|_crit = {b_crit_sym}")
    bc_num = float(b_crit_sym.subs({A: 1, lam: 2}).evalf())
    rho_ab = float((A / r - (b_crit_sym + 1) * r * sp.exp(-lam * r)).subs({A: 1, lam: 2, r: 1}).evalf())
    rho_bl = float((A / r - (b_crit_sym - 1) * r * sp.exp(-lam * r)).subs({A: 1, lam: 2, r: 1}).evalf())
    print(f"  (A=1, lam=2, r=1): |B|_crit={bc_num:.6f}, rho(|B|_crit+1)={rho_ab:+.6f}, rho(|B|_crit-1)={rho_bl:+.6f}")

    # Cromer Eq. (17) for A/r: term1 = 4/R^2 * int_0^R r^2*(A/r) dr = 2A
    # term2 = int_0^{pi/2} (A cos(th)/R) / (4 sin(th) + 3 - cos(2*th)) dth? Actually verify via direct integral:
    # Sigma(R) = 2 * int_R^{rmax} rho(r) r / sqrt(r^2 - R^2) dr -> for A/r = 2*A*arsinh(sqrt((rmax/R)^2 - 1))
    # Sigma_bar(<R) - Sigma(R) for A/r with common cutoff rmax -> lim_{rmax->inf} = A!
    # Check exact difference for A/r with common cutoff L >> R:
    L = sp.symbols("L", positive=True, real=True)
    # Using Gauss-like substitution: for fixed R=1, check numerical convergence of Sigma_bar(<1, L) - Sigma(1, L) -> A
    def sig_1r(R_v: float, L_v: float) -> float:
        return 2.0 * math.asinh(math.sqrt(max(0.0, (L_v / R_v) ** 2 - 1.0)))
    # Mean inside R=1: (2/R^2) int_0^R u * 2*arsinh(sqrt((L/u)^2 - 1)) du
    # Exact antiderivative of 2*u*arsinh(sqrt((L/u)^2-1)) is u^2*arsinh(...) + L*sqrt(L^2-u^2) - L^2? Check numerically via exact formula!
    # Actually d/du [u^2 arsinh(sqrt(L^2/u^2 - 1)) - L sqrt(L^2 - u^2)] = 2u arsinh(...) - u^2*(L/u^2)/sqrt(L^2-u^2) + L*u/sqrt(L^2-u^2) = 2u arsinh(...)!
    def ds_1r_exact(R_v: float, L_v: float) -> float:
        t_r = R_v * R_v * math.asinh(math.sqrt(L_v * L_v / (R_v * R_v) - 1.0)) - L_v * math.sqrt(L_v * L_v - R_v * R_v)
        t_0 = -L_v * L_v
        s_bar = (2.0 / (R_v * R_v)) * (t_r - t_0)
        return s_bar - sig_1r(R_v, L_v)
    print(f"  Exact cutoff-paired DeltaSigma_{{1/r}}(R=1, L=100,1000,10000): {[round(ds_1r_exact(1.0, L_v), 8) for L_v in (100.0, 1000.0, 10000.0)]} (limit=1.0)")
    print(f"  Sigma_{{1/r}}(R=1, r_max=10,100,1000,10000): {[round(sig_1r(1.0, x), 4) for x in (10.0, 100.0, 1000.0, 10000.0)]}")

    print("\n=== 3. COSMOLOGY FLOOR (B>=0, h=0.7) & TABLE 3 ARITHMETIC ===")
    # rho_crit(z=0) = 3 H0^2 / (8 pi G) in 1e12 M_sun / Mpc^3
    # H0 = 70 km/s/Mpc, G = 4.30091e-9 Mpc (km/s)^2 / M_sun
    h0 = 70.0
    g_mpc = 4.30091727e-9
    rho_crit_12 = 3.0 * h0 * h0 / (8.0 * math.pi * g_mpc) / 1e12
    # For rho = 1/r (A = 1e12 M_sun / Mpc^2), mean density inside r: M(r)/(4/3 pi r^3) = 2*pi*r^2 / (4/3 pi r^3) = 3/(2r)
    # Set 3/(2 r_200) = 200 * rho_crit_12 -> r_200 = 3 / (400 * rho_crit_12)
    r200_min = 3.0 / (400.0 * rho_crit_12)
    m200_min = 2.0 * math.pi * r200_min * r200_min
    print(f"  rho_crit(h=0.7) = {rho_crit_12:.6f} e12 M_sun/Mpc^3 -> B>=0 floor: r_200={r200_min:.6f} Mpc, M_200={m200_min:.6f} e12 M_sun")
    # Negative-B sharpness check
    m3_neg = float(m_sym.subs({A: 1.0, B: -1.6538, lam: 0.9467, R: 3.0}).evalf())
    m3_base = 2.0 * math.pi * 9.0
    rho_neg_min = 1.0 / (2.0 / 142.0) - 37211.0 * (2.0 / 142.0) * math.exp(-2.0)
    print(f"  Neg-B (lam=0.9467, B=-1.6538): M(3)={m3_neg:.3f}e12 ({m3_neg/m3_base*100:.1f}% of B=0); (lam=142, B=-37211): min(rho)={rho_neg_min:.4f} > 0")

    # Exact Fraction sums Table 3 Rank 21
    assert F("623.64") + F("217.88") + F("17.92") == F("859.44")
    assert F("623.64") + F("217.88") + F("19.60") == F("861.12")
    print(f"  Table 3 Rank 21 exact: 623.64+217.88+17.92=859.44 (10*ln6={10*math.log(6):.4f}); Katz=861.12")
    print(f"  Eq.(27)-Eq.(26): dRes={F('623.64')-F('573.32')}, dL={F('1740.63')-F('859.44')}")
    print(f"  P(rank21)/P(rank1)=exp(-18.44)={math.exp(-18.44):.3e}, P(rank21)/P(NFW1)=exp(+45.26)={math.exp(45.26):.3e}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
