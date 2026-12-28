"""Cross-paper checks.

(a) Fistler et al. PRFluids 5, 044308 (2020): rounding intervals for T11 = L11/u' (Table I)
    and d_p/Delta_min with Delta_min = 0.001 D, D = 14 (Sec. IV B).
(b) Martin, Grau, Jofre PRFluids 11, 014609 (2026): Re_lambda = sqrt(15 Re_L0) (p. 014609-5),
    Table II (p. 014609-7), Appendix B (p. 014609-20) resolution numbers, L/L0 = 5.5, N = 256.
(c) Identity: with L0 := u'^3/eps and u'^2 = 2k/3, sqrt(15 u' L0/nu) == 2k sqrt(5/(3 nu eps)).
"""
from math import sqrt, pi
import itertools
import sympy as sp

print("(a) Fistler Table I T11 = L11/u' with last-digit rounding intervals")
for case, L11, k, T11p in (("DNS", 1.006, 9.030, 0.409), ("ODT", 0.660, 8.866, 0.271)):
    vals = [L / sqrt(2 * kk / 3) for L, kk in itertools.product((L11 - 5e-4, L11 + 5e-4), (k - 5e-4, k + 5e-4))]
    print(f" {case}: L11/u' = {L11/sqrt(2*k/3):.5f}, interval [{min(vals):.5f}, {max(vals):.5f}], printed {T11p}")
nu, e = 0.014, 7.920
teta = sqrt(nu / e)
dmin = 0.001 * 14
for St, pr in ((1.0, 0.25), (5.0, 0.58)):
    dp = sqrt(18 * nu * St * teta / 800)
    dp2 = sqrt(18 * nu * St * 0.042 / 800)
    print(f" St={St}: d_p/Delta_min = {dp/dmin:.4f} (tau_eta unrounded), {dp2/dmin:.4f} (tau_eta=0.042), printed {pr}")
lam_lo = min(sqrt(10 * n * k / ee) for n in (0.0135, 0.0145) for k in (9.0295, 9.0305) for ee in (7.9195, 7.9205))
lam_hi = max(sqrt(10 * n * k / ee) for n in (0.0135, 0.0145) for k in (9.0295, 9.0305) for ee in (7.9195, 7.9205))
print(f" DNS lambda interval with nu in [0.0135,0.0145]: [{lam_lo:.4f}, {lam_hi:.4f}], printed 0.399")

print("\n(b) Martin et al. Table II: Re_L0 = rho0 u0 L0 / mu0, Re_lambda = sqrt(15 Re_L0)")
rows = {
    "A": (505.747, 17.994, 2.57e-7, 3.90e-5, 1.41e-6),
    "B": (726.844, 24.190, 2.08e-7, 6.10e-5, 1.15e-6),
    "C": (568.300, 20.156, 2.32e-7, 4.44e-5, 1.28e-6),
    "D": (432.309, 17.948, 2.71e-7, 3.51e-5, 1.49e-6),
    "E": (770.907, 28.689, 1.85e-7, 6.82e-5, 1.02e-6),
    "F": (1.799, 15.557, 3.20e-5, 1.49e-5, 1.76e-4),
    "G": (1.799, 15.557, 3.20e-5, 1.49e-5, 1.76e-4),
}
for c, (rho, u, L0, mu, L) in rows.items():
    ReL = rho * u * L0 / mu
    print(f" {c}: Re_L0 = {ReL:.3f}, Re_lambda = {sqrt(15*ReL):.3f}, L/L0 = {L/L0:.3f}")
ReL0 = 30**2 / 15
N, LL0 = 256, 5.5
eta_over_L0 = ReL0 ** -0.75  # eps0 = u0^3/L0, eta_u = (nu^3/eps0)^(1/4)
kmax_eta = pi * N / (LL0) * eta_over_L0
dh_eta = (LL0 / N) / eta_over_L0
print(f" Re_L0 = {ReL0}, kmax*eta_u = {kmax_eta:.4f} (printed ~6.78), dh/eta_u = {dh_eta:.4f} (~0.46)")
print(f" Pr0 = 3.5: kmax*eta_T = {kmax_eta/sqrt(3.5):.4f} (printed ~3.62), dh/eta_T = {dh_eta*sqrt(3.5):.4f} (~0.87)")
print(f" standard kmax*eta_u = 1.5 -> dh/eta_u = pi/1.5 = {pi/1.5:.4f} (printed ~2.1)")

print("\n(c) identity with L0 := u'^3/eps")
k, nu_, eps = sp.symbols("k nu epsilon", positive=True)
up = sp.sqrt(2 * k / 3)
L0s = up**3 / eps
print(" sqrt(15 Re_L0)^2 - 20k^2/(3 nu eps) =", sp.simplify(15 * up * L0s / nu_ - 20 * k**2 / (3 * nu_ * eps)))
for case, k_, e_ in (("DNS", 9.030, 7.920), ("ODT", 8.866, 7.88)):
    u_ = sqrt(2 * k_ / 3)
    print(f" {case}: u'^3/eps = {u_**3/e_:.4f} m, sqrt(15 Re_L0) = {sqrt(15*u_*(u_**3/e_)/0.014):.4f}")
print(" normalization exponents: eps^(2/3) eta^(5/3) = eps^(1/4) nu^(5/4):",
      sp.simplify(eps**sp.Rational(2, 3) * (nu_**sp.Rational(3, 4) * eps**sp.Rational(-1, 4))**sp.Rational(5, 3)
                  - eps**sp.Rational(1, 4) * nu_**sp.Rational(5, 4)) == 0)
