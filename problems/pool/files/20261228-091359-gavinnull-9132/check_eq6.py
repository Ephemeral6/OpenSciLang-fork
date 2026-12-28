"""Independent check of McGrath et al. 2026 (ApJ 1012:18) Eq. (5)/(6) stellar-mass probe.
Inputs: Table 1 (M_A=0.323, M_B=0.335 Msun, P_DWD=527.93 s, D=150 pc, SNR_tot(10 yr)=3652).
Eq. (6) noise ratio R = S_N(f_GW,0)/S_N(1 mHz) is not given in the paper; it is fixed by
requiring Eq. (6) == Eq. (5) at the Figure-1 settings (D=150 pc, T_obs=10 yr, i=90 deg)."""
from mpmath import mp, mpf, pi, sqrt, findroot, log
mp.dps = 30
GM_sun = mpf('1.3271244e20')        # m^3 s^-2 (IAU nominal)
GM_jup = mpf('1.2668653e17')        # m^3 s^-2 (IAU nominal)
c = mpf(299792458); yr = mpf('365.25') * 86400
q = GM_jup / GM_sun                  # M_Jup in Msun
MA0, MB, PDWD = mpf('0.323'), mpf('0.335'), mpf('527.93')
f = 2 / PDWD                         # Hz, held fixed
fmHz = f * 1000
chirp = lambda a, b: (a * b) ** mpf('0.6') / (a + b) ** mpf('0.2')

def eq5_snr(P, Mp, Mdwd):            # Eq. (5) inverted for SNR_res
    return 5 * (P / mpf('0.07')) ** (mpf(2) / 3) * Mp * ((Mdwd + Mp * q)) ** (-mpf(2) / 3)

def eq6_snr(P, Mp, MA, MB, R, D=150, T=10, sini=1):
    Md = MA + MB
    return (29 * P ** (mpf(2) / 3) * Mp * (Md + Mp * q) ** (-mpf(2) / 3)
            * (chirp(MA, MB) / mpf('0.5')) ** (mpf(5) / 3) * (mpf(150) / D) * sqrt(mpf(T) / 4)
            * fmHz ** (mpf(5) / 3) * R ** (-mpf(1) / 2) * sini)

Md0 = MA0 + MB
print("f_GW,0 [mHz] =", mp.nstr(fmHz, 8), " chirp mass [Msun] =", mp.nstr(chirp(MA0, MB), 8))
s5 = eq5_snr(1, 1, Md0)
print("Eq5 SNR_res(P=1yr,Mp=1MJup) =", mp.nstr(s5, 6))
base_noR = eq6_snr(1, 1, MA0, MB, 1)
R = (base_noR / s5) ** 2
print("Eq6 with R=1:", mp.nstr(base_noR, 6), " -> implied R = S_N(f)/S_N(1mHz) =", mp.nstr(R, 6))

# epsilon (McGrath 2026 Eq. 4 & 7): eps = K f_GW P / c, K = (2 pi G/P)^(1/3) Mp sin i/(Msys+Mp)^(2/3)
P = yr
K = (2 * pi * GM_sun / P) ** (mpf(1) / 3) * q / (Md0 + q) ** (mpf(2) / 3)
eps = K * f * P / c
print("K [m/s] =", mp.nstr(K, 6), " eps =", mp.nstr(eps, 6),
      " SNR_tot*eps/sqrt2 =", mp.nstr(3652 * eps / sqrt(2), 6),
      " diff vs Eq5 =", mp.nstr(100 * (3652 * eps / sqrt(2) / s5 - 1), 4), "%")

def thr(fun):
    return findroot(lambda m: fun(m) - 5, mpf('0.1'))
for scale in (mpf(1), mpf('1.05'), mpf('0.95'), mpf('1.001')):
    MA = MA0 * scale
    m6 = thr(lambda m: eq6_snr(1, m, MA, MB, R))
    m5 = thr(lambda m: eq5_snr(1, m, MA + MB))
    if scale == 1:
        b6, b5 = m6, m5
    print(f"M_A x {scale}: Eq6 threshold = {mp.nstr(m6, 7)} MJup ({mp.nstr(100*(m6/b6-1), 5)}%);"
          f"  Eq5-only (no chirp-mass term) = {mp.nstr(m5, 7)} ({mp.nstr(100*(m5/b5-1), 5)}%)")
    if scale == mpf('1.05'):
        print("   finite-diff dlnMp/dlnMA (5%):", mp.nstr(log(m6 / b6) / log(scale), 6))
    if scale == mpf('1.001'):
        print("   finite-diff dlnMp/dlnMA (0.1%):", mp.nstr(log(m6 / b6) / log(scale), 6))
print("analytic small-Mp: -1 + M_A/M_DWD =", mp.nstr(-1 + MA0 / Md0, 6))
print("closed form ratio (1/1.05MA+1/MB)/(1/MA+1/MB) - 1 =",
      mp.nstr(100 * ((1 / (MA0 * mpf('1.05')) + 1 / MB) / (1 / MA0 + 1 / MB) - 1), 6), "%")
# control: swap roles (raise M_B by 5%)
mB = thr(lambda m: eq6_snr(1, m, MA0, MB * mpf('1.05'), R))
print("control M_B x 1.05: Eq6 threshold change =", mp.nstr(100 * (mB / b6 - 1), 5), "%")
