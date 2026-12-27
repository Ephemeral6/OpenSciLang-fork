"""Summarise the complex Bloch scan (outputs of blochk.py).

python analyze.py DIR   (reads DIR/*.jsonl)
"""
import sys, glob, json, os, re, math
from fractions import Fraction
import numpy as np

recs = {}
for f in sorted(glob.glob(os.path.join(sys.argv[1], '*.jsonl'))):
    tag = re.sub(r'_r?\d$', '', os.path.basename(f)[:-6])        # drop chunk / rerun suffix
    rows = [json.loads(ln) for ln in open(f) if ln.strip()]
    if rows:
        recs.setdefault(tag, []).extend(rows)


def kf(r):
    return tuple(Fraction(x) for x in r['k'])


def den(k):
    return max(x.denominator for x in k)


def order(k):                  # order of the character, lcm of the denominators
    o = 1
    for x in k:
        o = o * x.denominator // math.gcd(o, x.denominator)
    return o


print('== certificates (floating point) and lowest values per data set ==')
for tag, R in recs.items():
    k0 = [r for r in R if all(x == 0 for x in kf(r))]
    nz = [r for r in R if not all(x == 0 for x in kf(r))]
    bad = [r['k'] for r in R if r['n_below_0'] or r['n_below_lo'] or r['odd_count']]
    rk = sorted({(r['rankJ'], all(x == 0 for x in kf(r))) for r in R})
    if not nz:
        print(f'{tag}: only k = 0 so far'); continue
    lo = min(nz, key=lambda r: r['lam'][0])
    print(f'{tag}: {len(R)} k-points (m={R[0]["m"]}, chain={R[0]["chain"]}); '
          f'points with any eigenvalue < 0 or < (1-1e-5)lam1: {len(bad)} {bad[:5]}; rank J {rk}')
    print(f'   max herm err {max(r["herm_err"] for r in R):.1e}, max pair split {max(r["pair_split"] for r in R):.1e}, '
          f'max |Ju| {max(r["Ju"] for r in R):.1e}, min |pivot| {min(r["min_pivot"] for r in R):.1e}')
    if k0:
        print(f'   Gamma (k=0): lowest {k0[0]["lam"][0]:.7f} (translation pseudo-zero modes; cluster {k0[0]["n_below_hi"]})')
    print(f'   smallest lam1 over k != 0: {lo["lam"][0]:.7f} at k = {lo["k"]}')
    if 'den' in tag:
        by = {}
        for r in nz:
            d = order(kf(r))
            if r['lam'][0] < by.get(d, (9e9,))[0]:
                by[d] = (r['lam'][0], r['k'])
        print('   per character order N = lcm of denominators (k occurs in index-N supercells): ' +
              '; '.join(f'N={d}: {v[0]:.4f} @({",".join(v[1])})' for d, v in sorted(by.items())))
        # minimum over k with |k| >= 1/4 (away from the acoustic region)
        far = [r for r in nz if np.linalg.norm([float(x) for x in kf(r)]) >= 0.25]
        fr = min(far, key=lambda r: r['lam'][0])
        print(f'   smallest lam1 with |k| >= 1/4: {fr["lam"][0]:.5f} at {fr["k"]}')
    if 'path' in tag:
        h = Fraction(1, 2)
        G, X, Mp, Rp = (0, 0, 0), (h, 0, 0), (h, h, 0), (h, h, h)
        names = {G: 'G', X: 'X', Mp: 'M', Rp: 'R'}
        byk = {kf(r): r for r in R}
        print('   path G-X-M-G-R-X|M-R, every 4th of 16 steps (k: three lowest values):')
        for A, B in [(G, X), (X, Mp), (Mp, G), (G, Rp), (Rp, X), (Mp, Rp)]:
            row = []
            for s in range(0, 17, 4):
                t = Fraction(s, 16)
                k = tuple(Fraction(a) + t * (Fraction(b) - Fraction(a)) for a, b in zip(A, B))
                if k not in byk:
                    row.append('-'); continue
                lam = byk[k]['lam']
                row.append(f'{names.get(k, "")}{lam[0]:.4f}/{lam[1]:.4f}/{lam[2]:.4f}')
            print(f'     {names[A]}-{names[B]}: ' + '  '.join(row))

# common points between data sets (mesh convergence)
print('\n== same k on several meshes ==')
tags = [t for t in recs if 'den' in t]
common = None
for t in tags:
    s = {kf(r) for r in recs[t]}
    common = s if common is None else common & s
for k in sorted(common, key=lambda k: (den(k), k)):
    if den(k) > 4:
        continue
    vals = '  '.join(f'{t}: {next(r["lam"][0] for r in recs[t] if kf(r) == k):.5f}' for t in tags)
    print(f'  k=({",".join(map(str, k))})  {vals}')

# acoustic branches near Gamma
print('\n== near Gamma: fit lam_i = a + b q^2 + c q^4, q = pi |k| (wave number, cube side 2) ==')
for t in [t for t in recs if t.startswith('gamma')]:
    R = recs[t]
    res = {}
    for name, sel in (('[100]', lambda k: k[1] == 0), ('[110]', lambda k: k[1] != 0 and k[2] == 0),
                      ('[111]', lambda k: k[2] != 0)):
        rr = sorted([r for r in R if sel(kf(r))], key=lambda r: kf(r)[0])
        q = np.array([np.pi * np.linalg.norm([float(x) for x in kf(r)]) for r in rr])
        out = []
        for br in range(2):
            lam = np.array([r['lam'][br] for r in rr])
            A = np.vstack([np.ones_like(q), q ** 2, q ** 4]).T
            co, *_ = np.linalg.lstsq(A, lam, rcond=None)
            out.append(co)
        res[name] = out
        print(f'  {t} {name}: ' + '; '.join(f'branch {i + 1}: a={c[0]:.5f} b={c[1]:.5f} c={c[2]:.4f}'
                                          for i, c in enumerate(out)) +
              f'   (q = {np.array2string(q, precision=4)})')
    b1 = res['[110]'][0][1]
    gfile = os.path.join(sys.argv[1], 'gmass_out.txt')
    mm = R[0]['m']
    gs = [float(ln.split('g = ')[1].split()[0]) for ln in open(gfile) if ln.startswith(f'm={mm} ')] if os.path.exists(gfile) else []
    if gs:
        g = float(np.mean(gs))
        c44 = b1 * g / 8
        cp = res['[110]'][1][1] * g / 8
        print(f'  {t} moduli (C = b g / 8, g = {g:.5f}, spread {max(gs) - min(gs):.1e}): C44 = {c44:.5f} '
              f'(also from [100]: {res["[100]"][0][1] * g / 8:.5f})  C\' = {cp:.5f}  A_Z = C44/C\' = {c44 / cp:.5f}  '
              f'2/5(2C\'+3C44) = {0.4 * (2 * cp + 3 * c44):.5f}  [111]: {res["[111]"][0][1] * g / 8:.5f} vs (2C\'+C44)/3 = {(2 * cp + c44) / 3:.5f}')
        print(f'  {t} unrounded (mean g): C44 = {c44:.8f}  C\' = {cp:.8f}  A_Z = {c44 / cp:.8f}  2/5(2C\'+3C44) = {0.4 * (2 * cp + 3 * c44):.8f}; '
              f'range over the {len(gs)} directional g: C44 {b1 * min(gs) / 8:.6f}-{b1 * max(gs) / 8:.6f}, '
              f'C\' {res["[110]"][1][1] * min(gs) / 8:.6f}-{res["[110]"][1][1] * max(gs) / 8:.6f}')
    print(f'  {t} ratios: b[110]_2/b[110]_1 = {res["[110]"][1][1] / b1:.4f}  b[100]/b[110]_1 = {res["[100]"][0][1] / b1:.4f}'
          f'  b[111]/b[110]_1 = {res["[111]"][0][1] / b1:.4f}  b[100]_2/b[100]_1 = {res["[100]"][1][1] / res["[100]"][0][1]:.4f}'
          f'  b[111]_2/b[111]_1 = {res["[111]"][1][1] / res["[111]"][0][1]:.4f}')
