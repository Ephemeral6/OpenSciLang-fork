# Independent recomputation for Axioms 2023, 12(4), 348, Table 1 example
# Inputs (Table 1): P=9.12 d, Rp/R*=0.03, a/R*=27.09, i=90 deg, R*=1.00 Rsun, M*=3.21 Msun
# Eq.(8) as printed: P^2 ~ 4*pi/(G M*) a^3 ; standard Kepler III uses 4*pi^2.  Eq.(9): R* ~ M*^0.8
from mpmath import mp, mpf, pi, asin, sqrt, cbrt
mp.dps = 30
GM_sun = mpf('1.3271244e20')   # m^3 s^-2, IAU 2015 nominal
R_sun  = mpf('6.957e8')        # m, IAU 2015 nominal
day = mpf(86400)
P_d, k, aR_tab, Rs_tab, Ms = mpf('9.12'), mpf('0.03'), mpf('27.09'), mpf('1.00'), mpf('3.21')
P = P_d*day
a_std = cbrt(GM_sun*Ms*P**2/(4*pi**2))
a_4pi = cbrt(GM_sun*Ms*P**2/(4*pi))
Rs9 = Ms**mpf('0.8')
def T14(aR, b=0): return P_d*24/pi*asin(sqrt((1+k)**2-b**2)/aR)   # hours, circular, i=90
def T23(aR, b=0): return P_d*24/pi*asin(sqrt((1-k)**2-b**2)/aR)
def Tapprox(aR): return P_d*24/pi*(1+k)/aR
print('a (4pi^2) [AU] =', mp.nstr(a_std/mpf('1.495978707e11'),8))
print('R* from eq.(9) [Rsun] =', mp.nstr(Rs9,8))
rows = [('R*=1.00, 4pi^2', a_std/(Rs_tab*R_sun)),
        ('R*=eq9, 4pi^2', a_std/(Rs9*R_sun)),
        ('table a/R*=27.09', aR_tab),
        ('R*=1.00, 4pi (as printed)', a_4pi/(Rs_tab*R_sun)),
        ('R*=eq9, 4pi (as printed)', a_4pi/(Rs9*R_sun))]
for name, aR in rows:
    print(f'{name:28s} a/R*={mp.nstr(aR,8):>12s}  T14={mp.nstr(T14(aR),6):>9s} h  T23={mp.nstr(T23(aR),6):>9s} h  approx P/pi*(1+k)/(a/R)={mp.nstr(Tapprox(aR),6)} h')
# sensitivity to constants: G*Msun from CODATA G and Msun=1.98847e30, Rsun=6.96e8
G = mpf('6.67430e-11'); Msun = mpf('1.98847e30')
for Rsun2 in (mpf('6.957e8'), mpf('6.96e8')):
    a2 = cbrt(G*Msun*Ms*P**2/(4*pi**2))
    print('alt consts Rsun=%s: a/R*(R*=1)=%s, a/R*(eq9)=%s, T14 eq9=%s h' % (mp.nstr(Rsun2,4), mp.nstr(a2/Rsun2,7), mp.nstr(a2/(Rs9*Rsun2),7), mp.nstr(T14(a2/(Rs9*Rsun2)),6)))
# negative control: ratio of the two a/R* must equal Rs9 exactly; T14 ratio approx Rs9
print('ratio check a/R*(1)/a/R*(eq9) =', mp.nstr((a_std/R_sun)/(a_std/(Rs9*R_sun)),8))
# secondary items: in-domain baseline M*=1 (eq.9 gives R*=1), cadence counts at 30 min, +10% mass sensitivity
aR1 = cbrt(GM_sun*1*P**2/(4*pi**2))/R_sun
print('baseline M*=1: a/R* =', mp.nstr(aR1,6), ' T14 =', mp.nstr(T14(aR1),5), 'h  samples(30 min) =', mp.nstr(T14(aR1)*2,4))
for name, aR in rows[:2]:
    print(name, 'samples in T14 at 30 min cadence =', mp.nstr(T14(aR)*2,5))
print('+10% M*: R* change =', mp.nstr((mpf('1.1')**mpf('0.8')-1)*100,5), '%,  a/R* change =', mp.nstr((mpf('1.1')**(mpf(1)/3-mpf('0.8'))-1)*100,4), '%')
print('Rp for rp=0.03: R*=1 ->', mp.nstr(k*1*R_sun/mpf('6.3781e6'),4), 'R_earth(equatorial 6378.1 km); R*=eq9 ->', mp.nstr(k*Rs9*R_sun/mpf('6.3781e6'),4))
