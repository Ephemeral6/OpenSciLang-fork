"""Float control for a verify3.py certificate: Parseval pairing with a wide Gaussian (exercises the tail formulas).
H(x) = exp(-|x|^2/s^2), H^(k) = pi^{3/2} s^3 exp(-s^2 k^2/4).
  space:      int H dmu     = 1 + lam [ int H(r) dsigma'(r) ],  sigma' = shells + ramps + tails - D r^2 1_{r<R} dr
  frequency:  (2 pi)^-3 int H^(k) (1 + lam G(k)) 4 pi k^2 dk
(the uniform density D r^2 on all of R^3 is dropped on both sides: it pairs to D int H dx on the space side and to a
 delta at k = 0 on the frequency side.)  usage: python control3.py cert.json [s]
"""
import json, sys
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import quad

c = json.load(open(sys.argv[1])); s = float(sys.argv[2]) if len(sys.argv) > 2 else 12.0
f = lambda x: float(Fr(x))
R, D, lam, h = f(c['R']), f(c['D']), f(c['lam']), f(c['h'])
rad = np.array([f(x) for x in c['radii']]); wt = np.array([f(x) for x in c['weights']])
be = np.array([f(x) for x in c['ramp_ends']]); ac = np.array([f(x) for x in c['ramp_coef']])
tq = np.array([f(x) for x in c.get('tail_q', [])]); te = np.array([f(x) for x in c.get('tail_eps', [])])
tp = 2*np.pi*np.array(c.get('tail_phase', []), float)/3; tc = np.array([f(x) for x in c.get('tail_coef', [])])
H = lambda r: np.exp(-(r/s)**2)

def space():
    v = wt @ H(rad)
    v += sum(a*quad(lambda r: 2*r/h*H(r), b - h, b)[0] for a, b in zip(ac, be))
    v -= D*quad(lambda r: r*r*H(r), 0, R, limit=400)[0]
    rr = np.linspace(R, R + 8*s + 60, 400001); dr = rr[1] - rr[0]
    wS = np.ones_like(rr); wS[1:-1:2] = 4; wS[2:-1:2] = 2; wS *= dr/3
    base = rr*H(rr)*wS
    for i in range(0, len(tq), 100):
        sl = slice(i, i + 100)
        v += tc[sl] @ (np.exp(-te[sl, None]*(rr - R))*np.sin(tq[sl, None]*rr + tp[sl, None]) @ base)
    return 1 + lam*v

def J(w, phi, e):
    a = w*R + phi
    return (e*np.cos(a) - w*np.sin(a))/(e*e + w*w)
def G(k):
    k = np.atleast_1d(k); x = k*R
    ball = (np.sin(x) - x*np.cos(x))/k**3
    ramp = 4*np.sin(k[:, None]*(be - h/2))*np.sin(k[:, None]*h/2)/(h*k[:, None]**2)
    tl = (J(k[:, None] - tq, -tp, te) - J(k[:, None] + tq, tp, te))/(2*k[:, None]) if len(tq) else np.zeros((len(k), 0))
    return np.sinc(np.outer(k, rad)/np.pi) @ wt + ramp @ ac - D*ball + tl @ tc
def freq():
    kmax = 12/s*4; k = np.linspace(1e-7, kmax, 200001); dk = k[1] - k[0]
    wS = np.ones_like(k); wS[1:-1:2] = 4; wS[2:-1:2] = 2; wS *= dk/3
    g = np.concatenate([G(k[i:i+2000]) for i in range(0, len(k), 2000)])
    Hh = np.pi**1.5*s**3*np.exp(-(s*k)**2/4)
    return (wS*Hh*(1 + lam*g)*4*np.pi*k*k).sum()/(2*np.pi)**3
a, b = space(), freq()
print(f's = {s}: pairing space {a:.12f}  frequency {b:.12f}  difference {a - b:.2e}')
