"""Consistency of the two QE McMillan-Allen-Dynes Tc values in Johansson et al.,
J. Appl. Phys. 131, 063902 (2022), Sec. III.C, Eq. (7). Run: python check_mcmillan.py
Requires numpy, scipy. Figure readings (Fig. 6) are listed below with how they were obtained.
"""
import numpy as np
from scipy.optimize import brentq

KB = 8.617333262e-5  # eV/K


def D(lam, mu, inj=None):
    if inj == 'den':
        return lam - mu * (1 - 0.62 * lam)
    return lam * (1 - 0.62 * mu) - mu          # Eq. (7) as printed == lam - mu*(1+0.62 lam)


def tc(wlog, lam, mu, inj=None):
    return wlog / 1.2 * np.exp(-1.04 * (1 + lam) / D(lam, mu, inj))


def ratio(lam, mu_lo=0.01, mu_hi=0.16, inj=None):
    return np.exp(1.04 * (1 + lam) * (1 / D(lam, mu_hi, inj) - 1 / D(lam, mu_lo, inj)))


def f1(lam, mu):
    L1 = 2.46 * (1 + 3.8 * mu)
    return (1 + (lam / L1) ** 1.5) ** (1 / 3)


def f2(lam, mu, r):  # r = omega_2 / omega_log
    L2 = 1.82 * (1 + 6.3 * mu) * r
    return 1 + (r - 1) * lam ** 2 / (lam ** 2 + L2 ** 2)


print('== positive controls from Sec. III.B ==')
d = 0.01412
print(f'  T_delta = 2*14.12 meV/(9 kB) = {2*d/(9*KB):.3f} K (paper 36.4 K)')
tfd, tdf = 39 + 2.54, 39 - 7.70
dfd, ddf = 9 * KB * tfd / 2 * 1e3, 9 * KB * tdf / 2 * 1e3
print(f'  FD {tfd:.2f} K, DFPT {tdf:.2f} K (Conclusion: 41.54, 31.30); implied delta {dfd:.3f}, {ddf:.3f} meV, mean {(dfd+ddf)/2:.3f} meV')
print(f'  gap: Delta = 3.5/9*delta = {3.5/9*14.12:.3f} meV; with factor rounded to 0.39: {0.39*14.12:.3f} meV (paper 5.51)')

print('== main test at 0 GPa (QE, lambda = 0.649) ==')
lam0, t16, t01 = 0.649, 9.45, 38.7
R0 = ratio(lam0)
wlog = 1.2 * t16 / np.exp(-1.04 * (1 + lam0) / D(lam0, 0.16))
print(f'  R(0.649) = {R0:.4f};  observed 38.7/9.45 = {t01/t16:.4f}')
print(f'  omega_log implied by 9.45 K: {wlog:.1f} K = {wlog*KB*1e3:.2f} meV')
print(f'  predicted Tc(mu*=0.01) = {R0*t16:.2f} K  (paper 38.7 K, diff {t01-R0*t16:+.2f} K);  Tc(mu*=0) = {tc(wlog, lam0, 0.0):.2f} K')
for dl in (-0.0005, 0.0005):
    print(f'  lambda {lam0+dl:.4f}: Tc(0.01) = {ratio(lam0+dl)*t16:.2f} K')
for t16r in (9.445, 9.455):
    print(f'  Tc(0.16) = {t16r} (rounding): Tc(0.01) = {R0*t16r:.3f} K')
lam_fit = brentq(lambda L: ratio(L) - t01 / t16, 0.4, 1.2)
w_fit = 1.2 * t16 / np.exp(-1.04 * (1 + lam_fit) / D(lam_fit, 0.16))
print(f'  lambda that reproduces both numbers with one omega_log: {lam_fit:.4f} (omega_log {w_fit:.1f} K)')
mu_fit = brentq(lambda m: ratio(lam0, 0.01, m) - t01 / t16, 0.05, 0.3)
print(f'  alternatively, the "0.16" run would need mu* = {mu_fit:.4f} at lambda 0.649')
lam_fig8 = 0.643
print(f'  Fig. 8 equilibrium lambda 0.643: Tc(0.01)/Tc(0.16) = {ratio(lam_fig8):.4f}; x9.45 = {ratio(lam_fig8)*t16:.2f} K')

print('== alternative: full Allen-Dynes with strong-coupling factors ==')
for r in (1.0, 1.1, 1.2, 1.5):
    Rf = R0 * f1(lam0, 0.01) * f2(lam0, 0.01, r) / (f1(lam0, 0.16) * f2(lam0, 0.16, r))
    print(f'  omega2/omega_log = {r}: ratio {Rf:.4f} -> Tc(0.01) = {Rf*t16:.2f} K')

print('== figure 6 readings (pixel digitisation of the 700x644 JPEG on the AIP page) ==')
# y calibration: rows of green FD stars at 0 GPa (41.54 K, row 272.0) and -20 GPa (77.39 K, row 43.4)
# -> Tc = (536.9 - row)/6.377. Check: blue filled square at 0 GPa reads 9.2 K vs text 9.45 K.
# Blue open squares: centre = mean of top/bottom edge rows; filled squares: mean of body rows.
FIG = {  # p (GPa): (Tc mu*=0.16 filled, Tc mu*=0.01 open)
    -20: (41.0, 62.8), -15: (28.3, 54.7), -10: (19.8, 48.9),
    15: (3.0, 27.9), 20: (2.1, 25.9), 25: (1.8, 23.8),
}
TEXT_LAM = {-20: 1.498, 0: 0.649, 25: 0.476}
for p, (a, b) in FIG.items():
    rr = b / a
    lam_imp = brentq(lambda L: ratio(L) - rr, 0.3, 3.0)
    # sensitivity: +-0.3 K on each reading
    lo = brentq(lambda L: ratio(L) - (b - 0.3) / (a + 0.3), 0.3, 3.0)
    hi = brentq(lambda L: ratio(L) - (b + 0.3) / max(a - 0.3, 0.05), 0.2, 3.0)
    extra = f'; text lambda {TEXT_LAM[p]} -> ratio {ratio(TEXT_LAM[p]):.3f}' if p in TEXT_LAM else ''
    print(f'  p={p:+3d}: read {a:5.1f} / {b:5.1f} K, ratio {rr:6.3f}, implied lambda {lam_imp:.3f} [{hi:.3f}, {lo:.3f}]{extra}')

print('== error injection ==')
print(f'  (i) 38.7 replaced by {R0*t16:.2f}: diff {R0*t16 - R0*t16:+.2f} K -> passes')
Ri = ratio(lam0, inj='den')
print(f'  (ii) denominator lambda - mu*(1-0.62 lambda): ratio {Ri:.4f} -> Tc(0.01) {Ri*t16:.2f} K (detected: {abs(Ri-R0)/R0 > 0.01})')
for f in (0.8, 1.2):
    print(f'  (iii) omega_log x{f}: ratio {tc(f*wlog, lam0, 0.01)/tc(f*wlog, lam0, 0.16):.4f} (unchanged by design)')
print(f'  (iv) lambda = 0.630: Tc(0.01) = {ratio(0.630)*t16:.2f} K')
