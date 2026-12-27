"""Round an LP dual measure to exact fractions and choose lam (numerical step; the proof is verify_dual.py).
usage: python make_cert.py lp.json cert.json [bits]
"""
import json, sys
from fractions import Fraction as Fr
import numpy as np

src, dst = sys.argv[1], sys.argv[2]
bits = int(sys.argv[3]) if len(sys.argv) > 3 else 40
d = json.load(open(src)); q = 2 ** bits
R = Fr(str(d['R']))
rad = [min(Fr(round(x * q), q), R) for x in d['radii']]
wt = [Fr(round(x * q), q) for x in d['weights']]
D = Fr(round(d['D'] * q), q)
h = Fr(str(d['h'])) if d.get('ramp_ends') else None
be = [Fr(str(round(x, 9))) for x in d.get('ramp_ends', [])]
ac = [Fr(round(x * q), q) for x in d.get('ramp_coef', [])]
r = np.array([float(x) for x in rad]); w = np.array([float(x) for x in wt]); Df = float(D); Rf = float(R)
bf = np.array([float(x) for x in be]); af = np.array([float(x) for x in ac]); hf = float(h) if h else 1.0

def G(k):
    k = np.atleast_1d(np.asarray(k, float)); out = np.empty_like(k)
    for s in range(0, len(k), 4000):
        kk = k[s:s+4000]; x = kk * Rf; kc = np.maximum(kk, 1e-300)
        ball = np.where(x < 1e-2, Rf**3 * (1/3 - x**2/30), (np.sin(x) - x*np.cos(x)) / kc**3)
        val = np.sinc(np.outer(kk, r) / np.pi) @ w - Df * ball
        if len(bf):
            K2 = kk[:, None]; lo = bf - hf
            small = np.abs(K2) < 1e-4; Ks = np.where(small, 1.0, K2)
            rm = np.where(small, (bf**2 - lo**2)/hf, 2*(np.cos(Ks*lo) - np.cos(Ks*bf))/(hf*Ks**2))
            val += rm @ af
        out[s:s+4000] = val
    return out

K = 1.05 * np.sum(w / r) + 2 * np.sqrt(4 * af.sum() / hf) + 10
kf = np.arange(0, K, 0.002); g = G(kf)
i = np.where((g[1:-1] <= g[:-2]) & (g[1:-1] <= g[2:]))[0] + 1
mins = []
for j in i[np.argsort(g[i])[:80]]:
    a, b = kf[j-1], kf[j+1]
    for _ in range(80):
        m1, m2 = a + (b-a)/3, b - (b-a)/3
        if G(m1)[0] < G(m2)[0]: b = m2
        else: a = m1
    mins.append(((a+b)/2, G((a+b)/2)[0]))
mins.append((0.0, G(0.0)[0]))
kmin, gmin = min(mins, key=lambda t: t[1])
lam = Fr(int(1e9 / (-gmin * (1 + 2e-9))), 10**9) if gmin < -1 else Fr(1)
print(f'shells {len(rad)} ramps {len(be)}  min G = {gmin:.12f} at k = {kmin:.6f}  lam = {lam} = {float(lam):.9f}')
out = dict(source='dual LP (dual_dense.py), rounded by make_cert.py', license='CC BY 4.0',
           R=str(R), D=str(D), lam=str(lam), radii=[str(x) for x in rad], weights=[str(x) for x in wt])
if be: out.update(h=str(h), ramp_ends=[str(x) for x in be], ramp_coef=[str(x) for x in ac])
json.dump(out, open(dst, 'w'), indent=0)
