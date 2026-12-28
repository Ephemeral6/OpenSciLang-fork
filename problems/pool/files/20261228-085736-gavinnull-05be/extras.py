from fractions import Fraction as F
import math
# delta n from n_e = 1e21 cm^-3 at omega0 = 17 pi 1e14 rad/s (SI, CODATA)
e, me, eps0, c = 1.602176634e-19, 9.1093837015e-31, 8.8541878128e-12, 299792458.0
for ne_cm3, w in ((1e21, 17*math.pi*1e14), (1e-2, 2*math.pi*c/2e-3)):
    wp2 = ne_cm3*1e6*e*e/(eps0*me)
    print('n_e=%g cm^-3 omega=%.4e: lambda0=%.6e m (c=3e8: %.6e m) wp/w=%.4f dn=%.4e approx=%.4e' % (
        ne_cm3, w, 2*math.pi*c/w, 2*math.pi*3e8/w, math.sqrt(wp2)/w, 1-math.sqrt(1-wp2/w**2), wp2/(2*w**2)))
# Table I with Eq.(9), Omega << omega0: lam0/lam_j = 1, Lambda = 1e3 m, h = 1e-21, sqrt ratio 1e-5
for dn in (F(1,10**19), F(1,10**17), F(1,10**11), F(1,10**7)):
    print('Table I dn=%s  L_c=%.3e m' % (dn, float(F(1,2)/dn*1000/F(1,10**21)*F(1,10**5))))
# exact boost beta=3/5 of rest-frame scalars omega0=1, Omega=2, n=43/50
b, g = F(3,5), F(5,4)
dn = F(7,50); n = 1-dn
bo = lambda w, kz: (g*(w-b*kz), g*(kz-b*w))
w0p, k0p = bo(F(1), n); Op, KOp = bo(F(2), F(2))
dnp = 1 - k0p/w0p
print('boost: omega0p=%s Omegap=%s np=%s dnp=%s' % (w0p, Op, k0p/w0p, dnp))
Lform = lambda d, w0_, wj, Om_: F(1,2)/d*(abs(wj)/w0_)*(1/Om_)   # common factors dropped
for j in (-1, 1):
    print('naive boosted/rest L_c(%+d) = %s' % (j, Lform(dnp, w0p, w0p+j*Op, Op)/Lform(dn, F(1), 1+j*2, F(2))))
# phase mismatch on constant-n shell, optical case (omega0 units)
for j in (-1, 1):
    wj = 1 + 2*j; kz = n + 2*j; shell = n*abs(wj)*(1 if wj > 0 else -1)
    dk = kz - shell; kap = dn*1*2*F(1,10**17)/(4*abs(wj))
    lam0 = 352.94e-9; Lc = 0.5/0.14*abs(wj)*176.47e-9/1e-17*1e-5
    print('j=%+d dkz=%s |dk|/kappa=%.3e coh len pi/|dk|=%.5e m |dk|Lc/pi=%.4e' % (
        j, dk, float(abs(dk)/kap), math.pi/(float(abs(dk))*2*math.pi/lam0), float(abs(dk))*2*math.pi/lam0*Lc/math.pi))
# positive example r=1/100, s=h/2: |dk| L / pi with dk = dn*Omega
for j in (-1, 1):
    r = F(1,100); h = F(1,10**17)
    L_over_lam0 = F(1,2)/dn*abs(1+j*r)*(1/r)/h*(h/2)
    print('r=1/100 j=%+d |dk|L/pi = %s' % (j, dn*r*2*L_over_lam0))
