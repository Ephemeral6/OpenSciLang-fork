import sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '.')
import hcpv as H

t0 = time.time()
print(f'smooth split R={H.R0} w={H.W0}')
(a, h), e, g = H.ref()
print(f'own optimum   a={a:.10f} h={h:.10f} e*={e:.10f} grad={g}')
aw, hw = 0.971273859360120079, 0.792930158304216437
print(f'at lj-hcp-waves a,h: e={H.energy(aw, hw):.10f}  (record value -8.611070459371386)')

hm = H.Harm(a, h)
A, B = H.cell(a, h)
Brec = 2 * np.pi * np.linalg.inv(A).T          # rows: reciprocal vectors
rng = np.random.default_rng(12345)
best = (np.inf, None)
vals = []
for _ in range(1500):                           # random fractional wave vectors
    p = rng.random(3) @ Brec
    r, _ = hm.ratio(p); vals.append(r)
    if r < best[0]: best = (r, p)
print(f'1500 random wave vectors: min {min(vals):.6f} at p={best[1]}')
vals2 = []
for _ in range(1500):                           # near origin, |p| log-uniform in [1e-3, 0.3|b1|]
    d = rng.normal(size=3); d /= np.linalg.norm(d)
    k = 10**rng.uniform(-3, np.log10(0.3 * np.linalg.norm(Brec[0])))
    r, _ = hm.ratio(k * d); vals2.append(r)
    if r < best[0]: best = (r, k * d)
print(f'1500 near-origin wave vectors: min {min(vals2):.6f}; overall best {best[0]:.6f} at p={best[1]}')

for k in (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4):
    rx = hm.ratio([k, 0, 0])[0]; ry = hm.ratio([0, k, 0])[0]; rz = hm.ratio([0, 0, k])[0]
    print(f'|p|={k:.0e}: ratio along x {rx:.6f}  y {ry:.6f}  z {rz:.6f}')
# polar-angle scan at |p|=1e-3 (in-plane direction is irrelevant to O(p^2) by hexagonal symmetry)
th = np.linspace(0, np.pi / 2, 19)
sc = [hm.ratio(1e-3 * np.array([np.sin(t), 0, np.cos(t)]))[0] for t in th]
print('polar scan |p|=1e-3 (deg: ratio):', ' '.join(f'{np.degrees(t):.0f}:{s:.5f}' for t, s in zip(th, sc)))
f = lambda x: hm.ratio(x)[0]
res = minimize(f, best[1], method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-9, maxiter=4000))
print(f'Nelder-Mead refine from best: {res.fun:.6f} at p={res.x} |p|={np.linalg.norm(res.x):.2e}')
r, Z = hm.ratio([1e-3, 0, 0])
Z = Z / np.linalg.norm(Z[:3]); print('eigvec at p=1e-3 e_x (U_A, U_B normalised by |U_A|):', np.round(Z * np.exp(-1j * np.angle(Z[1])), 4))

w, Zz, Q, G = hm.zero_class()
print('zero class (sym strain + sublattice shift) generalised eigenvalues:', np.round(w, 4))

# control: consistency of harmonic Q/G with the direct supercell energy (3x1x1, p=b1/3)
sup = H.Super(a, h, (3, 1, 1), rb=14.0)
p = Brec[0] / 3
Qp, Gp = hm.QG(p); wv, Zv = H.eigh(Qp, Gp)
for idx in (0, 3):
    Zc = Zv[:, idx]
    u = np.array([np.real(Zc[3 * (i % 2):3 * (i % 2) + 3] * np.exp(1j * p @ sup.x[i])) for i in range(sup.N)])
    u -= u[0]
    for tt in (1e-3, 1e-4):
        dE, Gs, *_ = sup.EG(tt * u[1:].ravel(), False)
        print(f'control mode {idx}: Bloch ratio {wv[idx]:.6f}; supercell (E-E0)/G at t={tt:g}: {dE / Gs:.6f}')
print(f'time {time.time() - t0:.0f}s')
