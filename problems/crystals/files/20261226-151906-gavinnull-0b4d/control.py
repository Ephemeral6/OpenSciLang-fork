"""Formula control (not part of the proof): pair H(x) = exp(-|x|^2) with mu in space and in frequency.
space:     H(0) + lam*[ int exp(-r^2) dnu(r) - (D/4pi) int_{|x|<R} exp(-|x|^2) dx ]
frequency: (2pi)^-3 int Hhat(xi) F(|xi|) dxi,  Hhat(xi) = pi^(3/2) exp(-|xi|^2/4)
usage: python control.py cert.json
"""
import json, sys
import mpmath as mp
from fractions import Fraction as Fr

mp.mp.dps = 30
d = json.load(open(sys.argv[1]))
f = lambda s: mp.mpf(Fr(s).numerator) / Fr(s).denominator
R, D, lam = f(d['R']), f(d['D']), f(d['lam'])
r = [f(x) for x in d['radii']]; w = [f(x) for x in d['weights']]
h = f(d['h']) if d.get('ramp_ends') else None
b = [f(x) for x in d.get('ramp_ends', [])]; a = [f(x) for x in d.get('ramp_coef', [])]

space = sum(wi * mp.e ** (-ri ** 2) for ri, wi in zip(r, w))
space += sum(aj / h * (mp.e ** (-(bj - h) ** 2) - mp.e ** (-bj ** 2)) for bj, aj in zip(b, a))  # int 2r e^{-r^2}
space -= D * mp.quad(lambda t: t * t * mp.e ** (-t * t), [0, R])
space = 1 + lam * space

def F(k):
    if k == 0: return 1 + lam * (sum(w) + sum(aj * (bj ** 2 - (bj - h) ** 2) / h for bj, aj in zip(b, a)) - D * R ** 3 / 3)
    g = sum(wi * mp.sin(k * ri) / (k * ri) for ri, wi in zip(r, w))
    g += sum(aj * 2 * (mp.cos(k * (bj - h)) - mp.cos(k * bj)) / (h * k * k) for bj, aj in zip(b, a))
    g -= D * (mp.sin(k * R) - k * R * mp.cos(k * R)) / k ** 3
    return 1 + lam * g
pts = [mp.mpf(i) / 4 for i in range(0, 4 * 24 + 1)]
freq = mp.quad(lambda k: 4 * mp.pi * k * k * mp.pi ** 1.5 * mp.e ** (-k * k / 4) * F(k), pts) / (2 * mp.pi) ** 3
print('pairing with exp(-|x|^2): space', mp.nstr(space, 15), ' frequency', mp.nstr(freq, 15))
