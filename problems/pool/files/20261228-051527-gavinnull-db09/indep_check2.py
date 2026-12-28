"""Second independent pass (mpmath, 30 digits) for the float items and SI-unit items."""
import mpmath as mp
from fractions import Fraction as F
mp.mp.dps = 30
C = 299792458

# N4: v=3/5, w=(3/10, 2/5); correct alpha = atan(w_eta/w_xi); misprinted alpha' = atan(|w|/w_xi)
v, wx, wy = mp.mpf(3) / 5, mp.mpf(3) / 10, mp.mpf(2) / 5
w = mp.sqrt(wx**2 + wy**2)
def gen(a):
    return ((v**2 + w**2 + 2 * v * w * mp.cos(a)) - (v * w * mp.sin(a))**2) / (1 + v * w * mp.cos(a))**2
good = gen(mp.atan(wy / wx)); bad = gen(mp.atan(w / wx))
print('N4 |w| =', w, ' U^2 correct =', good, ' (2281/3481 =', mp.mpf(2281) / 3481, ')')
print('   misprint cos(alpha\') =', mp.cos(mp.atan(w / wx)), ' 3/sqrt(34) =', 3 / mp.sqrt(34))
print('   misprint U^2 =', bad, ' rel. diff (bad-good)/good =', (bad - good) / good)

# N5: Saha p.17 chi*lambda/c^2 vs Annalen p.906 kappa*lambda/V, SI, v = w = 3c/5
c = F(C); chi = lam = c - F(3, 5) * c
ok = c * (2 * c - chi - lam) / (2 * c - chi - lam + chi * lam / c)
bad5 = c * (2 * c - chi - lam) / (2 * c - chi - lam + chi * lam / c**2)
print('N5 1905 U/c =', ok / c, '; 1920 print U/c =', bad5 / c, '=', mp.mpf((bad5 / c).numerator) / (bad5 / c).denominator)

# N6: 30 km/s, relative excess = a*b
a = F(30000, C)
print('N6 a^2 for 30 km/s =', a * a, '=', mp.mpf((a * a).numerator) / (a * a).denominator)

# N8: v, w given in km/s but c in m/s
vk = F(3, 5) * c / 1000
res = (vk + vk) / (1 + vk * vk / c**2)
print('N8 output km/s =', mp.mpf(res.numerator) / res.denominator, ' /c =', mp.mpf((res * 1000 / c).numerator) / (res * 1000 / c).denominator)
