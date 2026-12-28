"""Independent recheck of turbulence-limit record 793e (and its verification 1a36).

Usage: python -I recheck.py DATA_DIR
DATA_DIR holds files from https://newton.dma.uniroma1.it/pipe/ named by the
database path with '/' replaced by '_'.  Needs numpy, scipy.
"""
import hashlib
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

D = sys.argv[1]
f = lambda p: os.path.join(D, p.replace('/', '_'))


def load(path):
    rows = []
    for line in open(path, encoding='utf-8', errors='replace'):
        t = line.split()
        if not t:
            continue
        try:
            rows.append([float(x.replace('D', 'E')) for x in t])
        except ValueError:
            continue
    return np.array(rows)


def peak(y, q, lo=5.0, hi=40.0):
    """grid max in lo<=y<=hi, then vertex of parabola through max and its two neighbours (in y)."""
    idx = np.where((y >= lo) & (y <= hi))[0]
    i = idx[np.argmax(q[idx])]
    x0, x1, x2 = y[i - 1:i + 2]
    f0, f1, f2 = q[i - 1:i + 2]
    A = np.array([[x0**2, x0, 1], [x1**2, x1, 1], [x2**2, x2, 1]])
    a, b, c = np.linalg.solve(A, [f0, f1, f2])
    yv = -b / (2 * a)
    return c - b * b / (4 * a), yv, i


# README case table (Re_tau, T u_tau/R)
RE = dict(B=495.6, C=1132.2, D=1972.0, E=3026.8, F=6006.4, G=12054.5)
T = dict(B=192.9, C=50.4, D=45.1, E=26.9, F=18.2, G=6.99, CFY=46.1, CL=52.8, CLL=45.3)
NG = dict(B=(768, 96, 768), C=(1792, 164, 1792), D=(3072, 243, 3072), E=(4608, 327, 4608),
          F=(9216, 546, 9216), G=(18432, 1024, 18432))
RN = dict(B=500, C=1140, D=2000, E=3000, F=6000, G=12000)
cases = list('BCDEFG')

print('== 0. SHA-256 of input files')
paths = {c: f'stat_new/Pipe_profiles_Retau{RN[c]}.dat' for c in cases}
paths.update(CFY='stat_2025/Retau1140_FY/Pipe_profile_Retau1140_FY.dat',
             CL='stat_2025/Retau1140_L/Pipe_profile_Retau1140_L.dat',
             CLL='stat_2025/Retau1140_LL/Pipe_profile_Retau1140_LL.dat')
for c in 'BCDEF':
    paths[c + '21'] = f'stat/Pipe_profiles_Retau{RN[c]}.dat'
other = {f'TKE{c}': f'tke_2024/pipe_tke_budget_Retau{RN[c]}.dat' for c in cases}
other.update(specG='spectra_1d/Retau12000/specth_Retau12000_yp15.dat',
             cospG='cospectra_1d/Retau12000/cospec_Retau12000_yp15.dat')
for k, p in {**paths, **other}.items():
    print(f'{k:5s} {hashlib.sha256(open(f(p), "rb").read()).hexdigest()}  {p}')

print('\n== 1. peaks of <uz uz>+ (col 4), window 5<=y+<=40, 3-point parabola')
prof = {k: load(f(p)) for k, p in paths.items()}
P = {}
for k, a in prof.items():
    pk, yv, i = peak(a[:, 0], a[:, 3])
    P[k] = pk
    dy = 0.5 * (a[i + 1, 0] - a[i - 1, 0])
    print(f'{k:5s} P={pk:.5f}  y+pk={yv:.2f}  grid max={a[i,3]:.5f}  dy+ near peak={dy:.2f}  first y+={a[0,0]:.4f}')
print(f'C-FY - C = {P["CFY"]-P["C"]:+.4f}')
print(f'C-L  - C = {P["CL"]-P["C"]:+.4f}')
print(f'C-LL - C = {P["CLL"]-P["C"]:+.4f}')
print(f'C-LL - C-L = {P["CLL"]-P["CL"]:+.4f}')
print('current - 2021: ' + ', '.join(f'{c} {P[c]-P[c+"21"]:+.4f}' for c in 'BCDEF'))

print('\n   grid in wall units (current B-G): R dtheta+, dz+ (Lz=15R)')
for c in cases:
    nt, nr, nz = NG[c]
    print(f'   {c} Rdth+={2*np.pi*RE[c]/nt:.2f}  dz+={15*RE[c]/nz:.2f}')

print('\n   pointwise C-FY - C on C grid points')
c0, c1 = prof['C'], prof['CFY']
cs = CubicSpline(c1[:, 0], c1[:, 3])
m = (c0[:, 0] >= 5) & (c0[:, 0] <= 40)
for yv, q in zip(c0[m, 0], c0[m, 3]):
    print(f'   y+={yv:6.2f}  cubic {cs(yv)-q:+.4f}  linear {np.interp(yv, c1[:,0], c1[:,3])-q:+.4f}')

print('\n== 2. time-averaging error estimates')
s_est = {}
# (a) D,E,F: TKE 2k+ peak (sub-window) vs profile trace peak (full window)
fsub = dict(D=10.6, E=10.7, F=3.7)
for c in 'BCDEFG':
    a = prof[c]
    tr = a[:, 3] + a[:, 4] + a[:, 5]
    pt = peak(a[:, 0], tr)[0]
    tk = load(f(f'tke_2024/pipe_tke_budget_Retau{RN[c]}.dat'))
    pk2 = peak(tk[:, 0], 2 * tk[:, 5])[0]
    line = f'{c}: profile trace peak {pt:.4f}, TKE 2k+ peak {pk2:.4f}, delta={pk2-pt:+.4f}'
    if c in fsub:
        fr = fsub[c] / T[c]
        sig = abs(pk2 - pt) * np.sqrt(fr / (1 - fr))
        s_est[c] = sig * np.sqrt(T[c])
        line += f'  f={fr:.3f}  sigma_full={sig:.4f}  s={s_est[c]:.4f}'
    print(line)
# (b) G spectra (fields 1379-1564) vs co-spectra (fields 1581-1611)
def specsum(p):
    a = load(f(p))
    n = np.round(2 * np.pi / a[:, 1])
    return np.sum(a[:, 4] / n), len(a), n.min(), n.max()
sp = specsum('spectra_1d/Retau12000/specth_Retau12000_yp15.dat')
co = specsum('cospectra_1d/Retau12000/cospec_Retau12000_yp15.dat')
dG = sp[0] - co[0]
print(f'G: sum nEzz/n spectra={sp[0]:.4f} (rows {sp[1]}, n {sp[2]:.0f}-{sp[3]:.0f}); cospectra={co[0]:.4f} (rows {co[1]}, n {co[2]:.0f}-{co[3]:.0f}); diff={dG:+.4f}')
nsp, nco = 1564 - 1379 + 1, 1611 - 1581 + 1
for lab, dt in (('profile window = fields 1379-1611', T['G'] / (1611 - 1379 + 1)),
                ('profile window = spectra window', T['G'] / nsp)):
    sG = abs(dG) / np.sqrt(1 / (nsp * dt) + 1 / (nco * dt))
    print(f'   {lab}: s={sG:.4f}')
    if 'G' not in s_est:
        s_est['G'] = sG
# (c) pipe-length variants
Teff = dict(CL=T['CL'] * 2, CLL=T['CLL'] * 3)
for k in ('CL', 'CLL'):
    s_est[k] = abs(P[k] - P['C']) / np.sqrt(1 / T['C'] + 1 / Teff[k])
    print(f'{k}: s={s_est[k]:.4f}')
vals = np.array(list(s_est.values()))
s1 = np.sqrt(np.mean(vals**2))
rho = 1 / np.sqrt((1 + T['C'] / Teff['CL']) * (1 + T['C'] / Teff['CLL']))
rng = np.random.default_rng(12345)
N = 4_000_000
X = rng.chisquare(4, N) + (1 + rho) * rng.chisquare(1, N) + (1 - rho) * rng.chisquare(1, N)
q05 = np.quantile(X, 0.05)
q6 = np.quantile(rng.chisquare(6, N), 0.05)
s2 = np.sqrt(len(vals) * s1**2 / q05)
print(f'estimates: ' + ', '.join(f'{k}={v:.4f}' for k, v in s_est.items()))
print(f'pooled rms s={s1:.4f}; rho={rho:.3f}; 5% quantile mixed={q05:.4f} (chi2_6: {q6:.4f}); 95% upper s={s2:.4f}')
s_ab = np.sqrt(np.mean([s_est[k]**2 for k in 'DEFG']))
print(f'(a)(b) only: s={s_ab:.4f}')
print('pipe-length 1-sigma S1/S2: ' + ', '.join(
    f'{k} {s1*np.sqrt(1/T["C"]+1/Teff[k]):.4f}/{s2*np.sqrt(1/T["C"]+1/Teff[k]):.4f}' for k in ('CL', 'CLL'))
      + f', CFY {s1*np.sqrt(1/T["C"]+1/T["CFY"]):.4f}/{s2*np.sqrt(1/T["C"]+1/T["CFY"]):.4f}')

print('\n== 3. fits')
x = np.log(np.array([RE[c] for c in cases]))
y = np.array([P[c] for c in cases])
Tv = np.array([T[c] for c in cases])
h = dict(log=lambda r: np.column_stack([np.ones_like(r), np.log(r)]),
         inv4=lambda r: np.column_stack([np.ones_like(r), -r**-0.25]))
Rv = np.array([RE[c] for c in cases])


def sigmas(name, extra_grid=0.077):
    if name == 'S1':
        return np.sqrt(s1**2 / Tv + 0.004**2)
    base = np.sqrt(s2**2 / Tv + 0.004**2)
    if name == 'S2':
        return base
    if name == 'S2b':
        return np.sqrt(base**2 + 0.025**2)
    return np.sqrt(base**2 + extra_grid**2)


def wls(X, yy, sg):
    W = 1 / sg**2
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    beta = cov @ (X.T @ (W * yy))
    return beta, cov


print('sigma_i:')
for S in ('S1', 'S2', 'S2b', 'S3'):
    print(f'  {S}: ' + ' '.join(f'{v:.4f}' for v in sigmas(S)))
for S in ('S1', 'S2', 'S2b', 'S3'):
    sg = sigmas(S)
    print(f'-- {S}')
    for law in ('log', 'inv4'):
        Xa = h[law](Rv)
        tr = slice(0, 4)
        beta, cov = wls(Xa[tr], y[tr], sg[tr])
        zs = []
        for j in (4, 5):
            pr = Xa[j] @ beta
            vp = Xa[j] @ cov @ Xa[j]
            zs.append((y[j] - pr) / np.sqrt(sg[j]**2 + vp))
        # increment G-F with B-E fit
        dx = Xa[5] - Xa[4]
        inc_pred = dx @ beta
        inc_obs = y[5] - y[4]
        zi = (inc_obs - inc_pred) / np.sqrt(sg[4]**2 + sg[5]**2 + dx @ cov @ dx)
        zi0 = (inc_obs - inc_pred) / np.sqrt(sg[4]**2 + sg[5]**2)
        # B-G fit
        betaA, covA = wls(Xa, y, sg)
        chi2 = np.sum(((y - Xa @ betaA) / sg)**2)
        W = 1 / sg**2
        Hm = Xa @ np.linalg.inv(Xa.T @ (Xa * W[:, None])) @ (Xa.T * W)  # hat matrix
        e = np.zeros(6); e[5] = 1; e[4] = -1
        cvec = e - dx @ np.linalg.inv(Xa.T @ (Xa * W[:, None])) @ (Xa.T * W)
        inc_predA = dx @ betaA
        ziA = (inc_obs - inc_predA) / np.sqrt(np.sum(cvec**2 * sg**2))
        print(f'  {law:4s} B-E: b={beta[1]:.4f} zF={zs[0]:+.2f} zG={zs[1]:+.2f} | inc obs {inc_obs:.4f}+-{np.hypot(sg[4],sg[5]):.4f} pred {inc_pred:.4f} z={zi:+.2f} (meas-only {zi0:+.2f})'
              f' | B-G chi2={chi2:.2f} inc pred {inc_predA:.4f} z={ziA:+.2f}')
print('S3 with 0.0767 instead of 0.077:')
sg = sigmas('S3', 0.0767)
for law in ('log', 'inv4'):
    Xa = h[law](Rv)
    betaA, covA = wls(Xa, y, sg)
    print(f'  {law} B-G chi2={np.sum(((y - Xa @ betaA) / sg)**2):.3f}')
print('control: shift all P by -0.0767 under S2:')
for law in ('log', 'inv4'):
    Xa = h[law](Rv); sg = sigmas('S2')
    for yy in (y, y - 0.0767):
        bA, _ = wls(Xa, yy, sg)
        print(f'  {law} chi2={np.sum(((yy - Xa @ bA)/sg)**2):.3f}', end='')
    print()
