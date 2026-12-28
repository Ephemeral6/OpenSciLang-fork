"""Side items in the record's attachment, recomputed independently."""
from mpmath import mp, mpf, pi, sqrt, exp, besselj, log
mp.dps = 25
h = mpf('6.62607015e-34'); kB = mpf('1.380649e-23'); c = mpf(299792458)
GM_sun = mpf('1.3271244e20'); q = mpf('1.2668653e17') / GM_sun
yr = mpf('365.25') * 86400; AU = mpf('1.495978707e11')
Md = mpf('0.658'); f = 2 / mpf('527.93')
# Eq.(5) period threshold at SNR=5, Mp = 1 MJup
print("Eq5 P(SNR=5, 1 MJup) =", mp.nstr(mpf('0.07') * (Md + q), 5), "yr")
# distance ratios (paper Sec 2.1: 2425 pc; footnote 7: 1756 pc)
print("2425/1756 =", mp.nstr(mpf(2425) / 1756, 5), " 2425/150 =", mp.nstr(mpf(2425) / 150, 4), " 1756/150 =", mp.nstr(mpf(1756) / 150, 4))
# IR: Planck at 15 um, Appendix values T_A=26300 K, T_B=19200 K, R_A=0.0298, R_B=0.0275 Rsun
lam = mpf('15e-6')
B = lambda T: 2 * h * c**2 / lam**5 / (exp(h * c / (lam * kB * T)) - 1)
F = lambda RA: RA**2 * B(26300) + mpf('0.0275')**2 * B(19200)
r = F(mpf('0.0298') * mpf('1.05')) / F(mpf('0.0298'))
print("R_A +5%: dF/F =", mp.nstr(r - 1, 5), " dlnF/dlnRA =", mp.nstr(log(r) / log(mpf('1.05')), 5))
# small-eps table, eps = 2 pi f a_bin sin i / c (McGrath 2026 Eq. 7 with Eq. 4)
def eps(Mp, P):
    Mt = Md + Mp * q
    a = (GM_sun * Mt * (P * yr)**2 / (4 * pi**2)) ** (mpf(1) / 3)
    return 2 * pi * f * a * Mp * q / Mt / c
for Mp, P in [(1, 1), (1, 10), (13, 10), (5, 3)]:
    e = eps(Mp, P); J = besselj(0, e)
    car = sqrt(1 - J**2); full = sqrt(2 * (1 - J)); lin = e / sqrt(2)
    print(f"Mp={Mp} P={P}: eps={mp.nstr(e,5)} carrier={mp.nstr(car,5)} full={mp.nstr(full,5)} eps/sqrt2={mp.nstr(lin,5)}"
          f" rel vs carrier={mp.nstr(lin/car-1,3)} vs full={mp.nstr(lin/full-1,3)}")
# comparison-paper arithmetic only (source values not checked): L = 4 pi R^2 sigma T^4
sig = mpf('5.670374419e-8'); Rs = mpf('6.957e8'); Ls = mpf('3.828e26')
L = 4 * pi * (mpf('0.012') * Rs)**2 * sig * mpf(5000)**4 / Ls
a = sqrt(mpf('8.87e-5') * Ls / (4 * pi * mpf('1361.27'))) / AU
Pd = sqrt(a**3 / mpf('0.58')) * mpf('365.25')
print("L(0.012 Rsun,5000 K) =", mp.nstr(L, 5), "Lsun; a(S=1361.27) =", mp.nstr(a, 4), "au; P =", mp.nstr(Pd, 5),
      "d; P(0.01 au) =", mp.nstr(sqrt(mpf('0.01')**3 / mpf('0.58')) * mpf('365.25'), 5), "d; R(L=8.87e-5) =",
      mp.nstr(sqrt(mpf('8.87e-5') * Ls / (4 * pi * sig * mpf(5000)**4)) / Rs, 5))
