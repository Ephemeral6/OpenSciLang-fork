"""Round an lp3.py solution to exact fractions and choose lam (numerical step; the proof is verify3.py).
usage: python make_cert3.py lp.json cert.json [margin]
  coefficients -> multiples of 2^-40 (eps, q kept as given decimals; the three phase columns of each tail are merged),
  lam = (1 - margin)/(-min G), min G located by a float scan (step 1e-4 up to 60, 1e-3 beyond) + golden section.
"""
import json, sys
from fractions import Fraction as Fr
import numpy as np

src, dst = sys.argv[1], sys.argv[2]
margin = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-7
d = json.load(open(src)); Q = 2**40
R = Fr(str(d['R'])); h = Fr(str(d['h']))
be = [R - h*round((float(R) - b)/float(h)) for b in d['ramp_ends']]
ac = [Fr(round(a*Q), Q) for a in d['ramp_coef']]
rad = [Fr(str(round(r, 9))) for r in d['radii']]
wt = [Fr(round(w*Q), Q) for w in d['weights']]
D = Fr(round(d['D']*Q), Q)
# merge the three phase columns of each (q, eps): sum_j c_j sin(qr + 2 pi j/3) = Im(e^{iqr} z), z = sum_j c_j e^{2 pi i j/3};
# write z as a nonnegative combination of the two phasors e^{2 pi i j/3} that bracket arg z (fewer terms, smaller sum c)
amp = {}
for q, e, j, cc in zip(d.get('tail_q', []), d.get('tail_eps', []), d.get('tail_phase', []), d.get('tail_coef', [])):
    amp[(q, e)] = amp.get((q, e), 0j) + cc*np.exp(2j*np.pi*j/3)
tq, te, tj, tc = [], [], [], []
for (q, e), z in sorted(amp.items()):
    a = np.angle(z) % (2*np.pi); j0 = int(a//(2*np.pi/3)) % 3; j1 = (j0 + 1) % 3
    u0, u1 = np.exp(2j*np.pi*j0/3), np.exp(2j*np.pi*j1/3)
    al, be_ = np.linalg.solve([[u0.real, u1.real], [u0.imag, u1.imag]], [z.real, z.imag])
    for jj, cc in ((j0, al), (j1, be_)):
        if cc > 0:
            tq.append(Fr(str(round(q, 9)))); te.append(Fr(str(round(e, 9)))); tj.append(jj); tc.append(Fr(int(cc*Q), Q))
print(f'tails: {len(d.get("tail_q", []))} columns, sum c {sum(d.get("tail_coef", [0])):.4f} -> {len(tq)} terms, sum c {float(sum(tc)):.4f}')
print(f'sum c {"<=" if sum(tc) <= D*R else ">"} D R = {float(D*R):.4f} (otherwise verify3.py checks pointwise positivity)')
keep = [i for i, a in enumerate(ac) if a > 0]; be = [be[i] for i in keep]; ac = [ac[i] for i in keep]
keep = [i for i, w in enumerate(wt) if w > 0]; rad = [rad[i] for i in keep]; wt = [wt[i] for i in keep]
keep = [i for i, c in enumerate(tc) if c > 0]
tq = [tq[i] for i in keep]; te = [te[i] for i in keep]; tj = [tj[i] for i in keep]; tc = [tc[i] for i in keep]

Rf, hf, Df = float(R), float(h), float(D)
pf = np.array([float(b - h/2) for b in be]); af = np.array([float(a) for a in ac])
rf = np.array([float(r) for r in rad]); wf = np.array([float(w) for w in wt])
qf = np.array([float(q) for q in tq]); ef = np.array([float(e) for e in te])
phf = 2*np.pi*np.array(tj, float)/3; cf = np.array([float(c) for c in tc])
def J(w, phi, e):
    a = w*Rf + phi
    return (e*np.cos(a) - w*np.sin(a))/(e*e + w*w)
def G(k):
    k = np.atleast_1d(np.asarray(k, float)); out = np.empty_like(k)
    for s in range(0, len(k), 2000):
        kk = np.maximum(k[s:s+2000], 1e-9); x = kk*Rf
        ball = np.where(x < 0.05, Rf**3*(1/3 - x**2/30 + x**4/840), (np.sin(x) - x*np.cos(x))/kk**3)
        ramp = 4*np.sin(kk[:, None]*pf)*np.sin(kk[:, None]*hf/2)/(hf*kk[:, None]**2)
        tl = (J(kk[:, None] - qf, -phf, ef) - J(kk[:, None] + qf, phf, ef))/(2*kk[:, None]) if len(qf) else np.zeros((len(kk), 0))
        out[s:s+2000] = np.sinc(np.outer(kk, rf)/np.pi) @ wf + ramp @ af - Df*ball + tl @ cf
    return out
S1 = float(sum(w/r for r, w in zip(rad, wt))); S2 = 4*float(sum(ac)/h); ST = float(sum(tc)); qm = float(max(tq)) if tq else 0.0
K = max(10.0, 2*qm + 2)
while S1/K + S2/K**2 + Df*(1 + K*Rf)/K**3 + (ST/(K*(K - qm)) if ST else 0) > 0.99: K *= 1.05
kf = np.concatenate([np.arange(1e-4, 60, 1e-4), np.arange(60, K + 1, 1e-3)]); g = G(kf)
i = np.flatnonzero((g[1:-1] <= g[:-2]) & (g[1:-1] <= g[2:])) + 1
i = i[np.argsort(g[i])[:300]]
mins = [(1e-4, G(1e-4)[0])]
gr = (np.sqrt(5) - 1)/2
for j in i:
    a, b = kf[j-1], kf[j+1]; c1, c2 = b - gr*(b - a), a + gr*(b - a); f1, f2 = G(c1)[0], G(c2)[0]
    for _ in range(60):
        if f1 < f2: b, c2, f2 = c2, c1, f1; c1 = b - gr*(b - a); f1 = G(c1)[0]
        else: a, c1, f1 = c1, c2, f2; c2 = a + gr*(b - a); f2 = G(c2)[0]
    mins.append(((a + b)/2, G((a + b)/2)[0]))
kmin, gmin = min(mins, key=lambda t: t[1])
lam = Fr(int((1 - margin)/(-gmin)*10**12), 10**12) if gmin < -1 + margin else Fr(1)
print(f'shells {len(rad)} ramps {len(be)} tails {len(tq)}  K(scan) {K:.0f}  min G = {gmin:.13f} at k = {kmin:.6f}  lam = {float(lam):.12f}')
out = dict(source=f'lp3.py (R={d["R"]}, h={d["h"]}, rows {d["rows"]}), rounded by make_cert3.py', license='CC BY 4.0',
           R=str(R), D=str(D), lam=str(lam), radii=[str(x) for x in rad], weights=[str(x) for x in wt],
           h=str(h), ramp_ends=[str(x) for x in be], ramp_coef=[str(x) for x in ac],
           tail_q=[str(x) for x in tq], tail_eps=[str(x) for x in te], tail_phase=tj, tail_coef=[str(x) for x in tc])
json.dump(out, open(dst, 'w'), indent=0)
