"""Round an LP solution of lp_ipm.py to exact fractions and choose lam (numerical step; the proof is verify.py).
usage: python make_cert.py lp.json cert.json [margin]
  lam = (1 - margin)/(-min G) where min G is located by a float scan + golden-section refinement.
"""
import json, sys
from fractions import Fraction as Fr
import numpy as np

src, dst = sys.argv[1], sys.argv[2]
margin = float(sys.argv[3]) if len(sys.argv) > 3 else 3e-8
d = json.load(open(src)); q = 2**40
R = Fr(str(d['R'])); h = Fr(str(d['h']))
be = [R - h*round((float(R) - b)/float(h)) for b in d['ramp_ends']]
ac = [Fr(round(a*q), q) for a in d['ramp_coef']]
rad = [Fr(str(round(r, 9))) for r in d['radii']]
wt = [Fr(round(w*q), q) for w in d['weights']]
D = Fr(round(d['D']*q), q)
keep = [i for i, a in enumerate(ac) if a > 0]; be = [be[i] for i in keep]; ac = [ac[i] for i in keep]
keep = [i for i, w in enumerate(wt) if w > 0]; rad = [rad[i] for i in keep]; wt = [wt[i] for i in keep]

Rf, hf, Df = float(R), float(h), float(D)
pf = np.array([float(b - h/2) for b in be]); af = np.array([float(a) for a in ac])
rf = np.array([float(r) for r in rad]); wf = np.array([float(w) for w in wt])
def G(k):
    k = np.atleast_1d(np.asarray(k, float)); out = np.empty_like(k)
    for s in range(0, len(k), 4000):
        kk = k[s:s+4000]; kz = np.where(kk == 0, 1.0, kk); x = kz*Rf
        ball = np.where(kk*Rf < 0.05, Rf**3*(1/3 - (kk*Rf)**2/30 + (kk*Rf)**4/840), (np.sin(x) - x*np.cos(x))/kz**3)
        ramp = np.where(kk[:, None] == 0, 2*(pf + 0*kk[:, None]),
                        4*np.sin(kz[:, None]*pf)*np.sin(kz[:, None]*hf/2)/(hf*kz[:, None]**2))
        out[s:s+4000] = np.sinc(np.outer(kk, rf)/np.pi) @ wf + ramp @ af - Df*ball
    return out
S1 = float(sum(w/r for r, w in zip(rad, wt))); S2 = 4*float(sum(ac)/h)
K = 10.0
while S1/K + S2/K**2 + Df*(1 + K*Rf)/K**3 > 0.99: K *= 1.05
kf = np.concatenate([np.arange(0, 60, 1e-4), np.arange(60, K + 1, 1e-3)]); g = G(kf)
i = np.flatnonzero((g[1:-1] <= g[:-2]) & (g[1:-1] <= g[2:])) + 1
i = i[np.argsort(g[i])[:200]]
mins = [(0.0, G(0.0)[0])]
gr = (np.sqrt(5) - 1)/2
for j in i:
    a, b = kf[j-1], kf[j+1]; c1, c2 = b - gr*(b - a), a + gr*(b - a); f1, f2 = G(c1)[0], G(c2)[0]
    for _ in range(60):
        if f1 < f2: b, c2, f2 = c2, c1, f1; c1 = b - gr*(b - a); f1 = G(c1)[0]
        else: a, c1, f1 = c1, c2, f2; c2 = a + gr*(b - a); f2 = G(c2)[0]
    mins.append(((a + b)/2, G((a + b)/2)[0]))
kmin, gmin = min(mins, key=lambda t: t[1])
lam = Fr(int((1 - margin)/(-gmin)*10**12), 10**12) if gmin < -1 + margin else Fr(1)
print(f'shells {len(rad)} ramps {len(be)}  K(scan) {K:.0f}  min G = {gmin:.13f} at k = {kmin:.6f}  lam = {float(lam):.12f}')
out = dict(source=f'lp_ipm.py (R={d["R"]}, h={d["h"]}, rows {d["rows"]}), rounded by make_cert.py', license='CC BY 4.0',
           R=str(R), D=str(D), lam=str(lam), radii=[str(x) for x in rad], weights=[str(x) for x in wt],
           h=str(h), ramp_ends=[str(x) for x in be], ramp_coef=[str(x) for x in ac])
json.dump(out, open(dst, 'w'), indent=0)
