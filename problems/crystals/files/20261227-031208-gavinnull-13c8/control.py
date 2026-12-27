"""Controls for a certificate (not part of the proof).
1. Formula check: pair mu with H = exp(-|x|^2) in space and in frequency (float quadrature); the two must agree.
2. Negative control: with lam' = lam*(1 + 1e-6) evaluate F at the scanned minimum point in Arb; it must be < 0.
usage: python control.py cert.json kmin
"""
import json, sys
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import quad
import flint
from flint import arb

c = json.load(open(sys.argv[1])); kmin = Fr(sys.argv[2])
R = Fr(c['R']); D = Fr(c['D']); lam = Fr(c['lam']); h = Fr(c['h'])
rad = [Fr(x) for x in c['radii']]; wt = [Fr(x) for x in c['weights']]
be = [Fr(x) for x in c['ramp_ends']]; ac = [Fr(x) for x in c['ramp_coef']]
Rf, Df, hf, lf = float(R), float(D), float(h), float(lam)
rf = np.array([float(x) for x in rad]); wf = np.array([float(x) for x in wt])
bf = np.array([float(x) for x in be]); af = np.array([float(x) for x in ac]); pf = bf - hf/2

def G(k):
    x = k*Rf
    ball = Rf**3/3 if k == 0 else (np.sin(x) - x*np.cos(x))/k**3
    ramp = 2*pf if k == 0 else 4*np.sin(k*pf)*np.sin(k*hf/2)/(hf*k*k)
    return float(np.sum(wf*np.sinc(k*rf/np.pi)) + ramp @ af - Df*ball)

# space side: H(0) + lam [ sum w e^{-r^2} + sum a int_{b-h}^b e^{-r^2} 2r/h dr - (D/4pi) int_{|x|<R} e^{-|x|^2} dx ]
ramps = np.sum(af*(np.exp(-(bf - hf)**2) - np.exp(-bf**2))/hf)
ballint = quad(lambda r: r*r*np.exp(-r*r), 0, Rf)[0]          # (1/4pi) int_{|x|<R} = int_0^R r^2 e^{-r^2} dr
space = 1 + lf*(np.sum(wf*np.exp(-rf**2)) + ramps - Df*ballint)
# frequency side: (2pi)^-3 int Hhat F, Hhat(xi) = pi^{3/2} e^{-|xi|^2/4}
f = lambda k: k*k*np.pi**1.5*np.exp(-k*k/4)*(1 + lf*G(k))*4*np.pi/(2*np.pi)**3
freq = sum(quad(f, a, a + 0.5, limit=200, epsabs=1e-14)[0] for a in np.arange(0, 20, 0.5))
print(f'Gaussian pairing: space {space:.12f}  frequency {freq:.12f}  diff {abs(space - freq):.1e}')

flint.ctx.prec = 128
def A(x): return arb(x.numerator)/arb(x.denominator)
def Garb(k):
    g = arb(0)
    for r, w in zip(rad, wt): x = k*A(r); g += A(w)*x.sin()/x
    sq = (k*A(h)/2).sin()
    for b, a in zip(be, ac): g += A(a)*4*(k*A(b - h/2)).sin()*sq/(A(h)*k*k)
    x = k*A(R); return g - A(D)*(x.sin() - x*x.cos())/(k*k*k)
lam2 = lam*(1 + Fr(1, 10**6))
F2 = 1 + A(lam2)*Garb(A(kmin))
print(f'negative control: lam*(1+1e-6), F({float(kmin)}) = {F2.str(10, radius=True)}  ->  {"F < 0" if F2 < 0 else "not negative"}')
