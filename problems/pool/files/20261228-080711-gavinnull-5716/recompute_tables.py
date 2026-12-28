"""Independent recomputation of Tables I and II of Fistler et al., PRFluids 5, 044308 (2020).

Formulas from the paper: Eq. (32) tau_eta = sqrt(nu/eps), eta = eps^(-1/4) nu^(3/4),
lambda = sqrt(10 nu k / eps); Sec. IV A Re_lambda = 2k sqrt(5/(3 nu eps));
Eq. (34) tau_p = St tau_eta, d_p = sqrt(18 nu St tau_eta rho_f/rho_p),
m_p = rho_p (pi/6) d_p^3, n_p = phi rho_f / m_p, with rho_f = 1 kg/m^3 (mu = nu).
"""
from fractions import Fraction as F
from math import sqrt, pi
import sympy as sp

# symbolic: Re_lambda = u' lambda / nu with u' = sqrt(2k/3), lambda = sqrt(10 nu k/eps)
k, nu, eps = sp.symbols("k nu epsilon", positive=True)
up = sp.sqrt(2 * k / 3)
lam = sp.sqrt(10 * nu * k / eps)
Re = sp.simplify(up * lam / nu)
print("Re_lambda^2 from u'*lambda/nu:", sp.simplify(Re**2))
print("Re_lambda^2 from 2k sqrt(5/(3 nu eps)):", sp.simplify((2 * k * sp.sqrt(sp.Rational(5, 3) / (nu * eps)))**2))
# standard isotropic definition lambda = sqrt(15 nu u'^2/eps)
print("lambda(15 nu u'^2/eps) - lambda(Eq.32):", sp.simplify(sp.sqrt(15 * nu * up**2 / eps) - lam))
# Fraction check of the prefactor: (2)^2 * 5/3 = 20/3
print("prefactor 4*5/3 =", F(4) * F(5, 3))

printed_I = {
    "DNS": dict(nu=0.014, eps=7.920, k=9.030, eta=0.024, teta=0.042, Re=70, lam=0.399, L11=1.006, T11=0.409),
    "ODT": dict(nu=0.014, eps=7.88, k=8.866, eta=0.024, teta=0.042, Re=68.9, lam=0.397, L11=0.660, T11=0.271),
}
print("\nTable I recomputation")
for case, d in printed_I.items():
    n, e, kk = d["nu"], d["eps"], d["k"]
    eta = e ** -0.25 * n ** 0.75
    teta = sqrt(n / e)
    lamv = sqrt(10 * n * kk / e)
    Rev = 2 * kk * sqrt(5 / (3 * n * e))
    upv = sqrt(2 * kk / 3)
    print(f"{case}: eta={eta:.5f} (printed {d['eta']}), tau_eta={teta:.5f} ({d['teta']}), "
          f"lambda={lamv:.5f} ({d['lam']}), Re={Rev:.3f} ({d['Re']}), "
          f"L11/T11={d['L11']/d['T11']:.4f} vs u'={upv:.4f}")

print("\nTable II recomputation (tau_eta from DNS row unrounded and printed 0.042)")
n, e = 0.014, 7.920
for teta_label, teta in (("unrounded", sqrt(n / e)), ("printed", 0.042)):
    eta = e ** -0.25 * n ** 0.75
    for St, rr, phi, mp_pr, np_pr, tp_pr, dpe_pr in ((1.0, 800, 0.4, 2.0e-5, 19844, 0.042, 0.15),
                                                     (5.0, 800, 0.4, 2.2e-4, 1818, 0.210, 0.34)):
        tp = St * teta
        dp = sqrt(18 * n * St * teta / rr)
        mp = rr * pi / 6 * dp ** 3
        mp_alt = 9 * pi * sqrt(2) / sqrt(rr) * (St * teta * n) ** 1.5
        npv = phi * 1.0 / mp
        print(f" [{teta_label}] St={St}: tau_p={tp:.4f} ({tp_pr}), dp/eta={dp/eta:.4f} ({dpe_pr}), "
              f"m_p={mp:.4e} [9pi sqrt2 form {mp_alt:.4e}] ({mp_pr}), n_p={npv:.1f} ({np_pr})")
