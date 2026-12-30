"""Float diagnostic of a 13c8/4ef6-format dual certificate (no tails): pair distribution and structure factor.
  g(r) = (radial density)/(D r^2) on the ramp boxes;  F(k) = 1 + lam G(k) on a grid.
usage: python diag.py cert.json      (about 5 s for the R = 60 certificate of record 4ef6)
"""
import json, math, sys
from fractions import Fraction as Fr
import numpy as np

c = json.load(open(sys.argv[1]))
f = lambda x: float(Fr(x))
D, h, lam, R = f(c['D']), f(c['h']), f(c['lam']), f(c['R'])
bj = np.array([f(x) for x in c['ramp_ends']]); a = np.array([f(x) for x in c['ramp_coef']])
rs = np.array([f(x) for x in c['radii']]); w = np.array([f(x) for x in c['weights']])
pj = bj - h/2
g = {round(b, 4): 2*aj/(h*D*p) for b, aj, p in zip(bj, a, pj)}
print('pair distribution: rms and max of g(r) - 1 on windows of width 2 (boxes without mass count as g = 0)')
r0 = 1.5
while r0 + 2 <= R:   # only windows inside (0, R]; beyond R the uniform exterior has g = 1 exactly
    vals = [g.get(round(r0 + h*(i + 1), 4), 0.0) - 1 for i in range(int(2/h))]
    print(f'  r in [{r0:5.1f}, {r0+2:5.1f}): rms {math.sqrt(sum(v*v for v in vals)/len(vals)):.4f}  max {max(abs(v) for v in vals):.4f}')
    r0 += 2
def G(k):
    k = k[:, None]
    ramp = ((4/h)*np.sin(k*pj)*np.sin(k*h/2)/k**2) @ a
    sh = np.sinc(k*rs/np.pi) @ w
    kk = k[:, 0]
    return ramp + sh - D*(np.sin(kk*R) - kk*R*np.cos(kk*R))/kk**3
ks = np.arange(0.01, 40, 0.0005)
F = np.concatenate([1 + lam*G(ks[i:i+5000]) for i in range(0, len(ks), 5000)])
print(f'min F on grid {F.min():.3e} at k = {ks[F.argmin()]:.4f}')
idx = np.flatnonzero((F[1:-1] > F[:-2]) & (F[1:-1] >= F[2:])) + 1
print('largest peaks of F:', ', '.join(f'k={ks[i]:.3f} F={F[i]:.1f}' for i in sorted(idx[np.argsort(-F[idx])][:6])))
idx2 = np.flatnonzero((F[1:-1] < F[:-2]) & (F[1:-1] <= F[2:])) + 1; idx2 = idx2[F[idx2] < 1e-3]
lowk = ks[idx2][ks[idx2] < 8]
print(f'near-zero local minima (F < 1e-3): {len(idx2)} in total, {len(lowk)} below k = 8, mean spacing there {np.diff(lowk).mean():.4f}'
      f' (2 pi/R = {2*np.pi/R:.4f})')
