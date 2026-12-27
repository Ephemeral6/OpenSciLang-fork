# Supplementary checks (verifier): (1) own-distance + exact equal-distance subtraction;
# (2) eta collapse at equal eta across distances; (3) mechanism: P(u_none>1) vs |z|/s.
# Usage: python plx_extra.py NPERDIST SEED
import sys
import numpy as np
from plxcheck import draw, GM, AU, PC, NRM, dot

N = int(float(sys.argv[1])); seed = int(sys.argv[2])


def prep(dpc, rng):
    parts = [draw(1_000_000, dpc, rng) for _ in range(N // 1_000_000)]
    D = {k: np.concatenate([p[k] for p in parts]) for k in ('s', 'dv', 'n1', 'n2', 'V', 'd2', 'z')}
    n1, n2, V, dv, d2, s = D['n1'], D['n2'], D['V'], D['dv'], D['d2'], D['s']
    d1 = dpc * PC
    nm = NRM(n1 + n2); P = lambda w: w - dot(w, nm)[:, None] * nm
    vc = np.sqrt(GM / (s * AU))
    v2 = V + dv
    mu1 = (V - dot(V, n1)[:, None] * n1) / d1
    mu2 = (v2 - dot(v2, n2)[:, None] * n2) / d2[:, None]
    Eeq = dot(V, n1)[:, None] * n1 - dot(V, n2)[:, None] * n2
    T = d1 * ((V - dot(V, n2)[:, None] * n2) / d2[:, None] - (V - dot(V, n1)[:, None] * n1) / d1)
    kZ = np.linalg.norm(P(T - Eeq), axis=1) / vc * dpc / (s / 1e4) ** 1.5
    uN = np.linalg.norm(P(dv), axis=1) / vc
    return dict(P=P, vc=vc, mu1=mu1, mu2=mu2, Eeq=Eeq, kZ=kZ, uN=uN, zs=np.abs(D['z']) / s,
                plx1=1000 * PC / d1, plx2=1000 * PC / d2, n=len(s))


print('== (1) own distance + subtract exact equal-distance term: excess P(u>1) over "none", no cut and n=3 cut')
dists = [25, 50, 100, 200]
cache = {}
for j, dpc in enumerate(dists):
    rng = np.random.default_rng(seed + j)
    S = prep(dpc, rng); cache[dpc] = S
    PN = np.mean(S['uN'] > 1)
    row = []
    for sg in [0.01, 0.02, 0.05, 0.1]:
        p1 = S['plx1'] + sg * rng.standard_normal(S['n']); p2 = S['plx2'] + sg * rng.standard_normal(S['n'])
        dd1 = 1000 * PC / p1; dd2 = 1000 * PC / p2
        u = np.linalg.norm(S['P'](dd2[:, None] * S['mu2'] - dd1[:, None] * S['mu1'] - S['Eeq']), axis=1) / S['vc']
        k = np.abs(p1 - p2) < 3 * np.sqrt(2) * sg
        row.append(f'{sg}: nocut {np.mean(u > 1) - PN:.4f} cut3 {np.mean(u[k] > 1) - np.mean(S["uN"][k] > 1):.4f}')
    print(f'd={dpc} retained={S["n"]} PN={PN:.4f} | ' + ' | '.join(row))

print('== (2) eta collapse, n=3: sigma chosen so eta matches across distances (s=20 kau)')
for eta in [0.69, 1.37, 2.74, 5.49]:
    out = []
    for dpc in dists:
        sg = 1000 * (20e3 / PC) / (dpc**2 * np.sqrt(2) * eta)
        if sg < 0.002 or sg > 2:
            continue
        S = cache[dpc]; rng = np.random.default_rng(seed + 100 + dpc)
        p1 = S['plx1'] + sg * rng.standard_normal(S['n']); p2 = S['plx2'] + sg * rng.standard_normal(S['n'])
        k = np.abs(p1 - p2) < 3 * np.sqrt(2) * sg
        dk = 100 * (np.median(S['kZ'][k]) / np.median(S['kZ']) - 1)
        dP = 100 * (np.mean(S['uN'][k] > 1) / np.mean(S['uN'] > 1) - 1)
        out.append(f'd={dpc} sig={sg:.4f} keep={k.mean():.3f} dkZ={dk:+.1f}% dPnone={dP:+.1f}%')
    print(f'eta={eta}: ' + ' ; '.join(out))

print('== (3) mechanism (no cut, all distances pooled): P(u_none>1), median u_none, by |z|/s bin')
zs = np.concatenate([cache[d]['zs'] for d in dists]); uN = np.concatenate([cache[d]['uN'] for d in dists])
for lo, hi in [(0, 0.1), (0.1, 0.25), (0.25, 0.5), (0.5, 1), (1, 2), (2, np.inf)]:
    k = (zs >= lo) & (zs < hi)
    print(f'|z|/s in [{lo},{hi}): frac={k.mean():.4f} P(u>1)={np.mean(uN[k] > 1):.4f} med_u={np.median(uN[k]):.4f}')
