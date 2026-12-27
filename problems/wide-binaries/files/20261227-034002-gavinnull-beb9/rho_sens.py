"""Sensitivity of the main-kernel prediction to correlated parallax errors of the two stars.
True Var(dvarpi) = s1^2 + s2^2 - 2 c s1 s2, so rho = sqrt(1 - 2 c s1 s2 / (s1^2 + s2^2)); the cut
stays at b * sqrt(s1^2 + s2^2) in catalogue units. Also a constant rho = 0.8 case.
Usage: python rho_sens.py CAT.npz PAIRS_CSV KERNEL.npz OUT.json  (apply.py must be importable)
"""
import sys, csv, json
import numpy as np
from apply import Kernel, PC_AU

cat, pairs_csv, kpath, outp = sys.argv[1:5]
z = np.load(cat); c = {k: z[k] for k in z.files}
p1, e1, e2 = c['parallax1'], c['parallax_error1'], c['parallax_error2']
sig = np.hypot(e1, e2)
b = np.where(c['pairdistance']*3600.0 > 4, 3.0, 6.0)
ok = np.isfinite(np.abs(p1 - c['parallax2'])/sig)
eta = p1**2*(c['sep_AU']/PC_AU)/1000.0/sig
both = lambda k, f: f(c[k + '1']) & f(c[k + '2'])
Q = (both('ruwe', lambda t: (t > 0) & (t < 1.4)) & both('astrometric_params_solved', lambda t: t == 31)
     & both('parallax_over_error', lambda t: t > 20) & (c['R_chance_align'] < 0.1) & (p1 > 4)) & ok
s = c['sep_AU']
key = {(int(a), int(bb)): i for i, (a, bb) in enumerate(zip(c['source_id1'], c['source_id2']))}
HA = {}
with open(pairs_csv) as fh:
    for r in csv.DictReader(fh):
        HA.setdefault(r['bin_au'], []).append(key[(int(r['source_id1']), int(r['source_id2']))])
rng = lambda lo, hi: (s >= lo) & (s < hi)
samples = [('ALL any-s', np.nonzero(ok)[0]), ('Q any-s', np.nonzero(Q)[0])]
samples += [(f'HA {k}', np.array(v)) for k, v in sorted(HA.items())]
samples += [('Q 2000-30000', np.nonzero(Q & rng(2000, 30000))[0]),
            ('Q100 2000-30000', np.nonzero(Q & rng(2000, 30000) & (p1 > 10))[0]),
            ('Q 20000-30000', np.nonzero(Q & rng(20000, 30000))[0]),
            ('Q100 10000-20000', np.nonzero(Q & rng(10000, 20000) & (p1 > 10))[0]),
            ('Q100 20000-30000', np.nonzero(Q & rng(20000, 30000) & (p1 > 10))[0]),
            ('Q100 30000-50000', np.nonzero(Q & rng(30000, 50000) & (p1 > 10))[0])]
K = Kernel(kpath)
cases = {'c=0': None, 'c=-0.2': -0.2, 'c=+0.2': 0.2, 'c=+0.36': 0.36, 'c=+0.5': 0.5, 'rho=0.8': 'const'}
out = {}
for name, idx in samples:
    row = {'N': int(len(idx))}
    for lab, cc in cases.items():
        if cc is None:
            r = np.ones(len(idx))
        elif cc == 'const':
            r = np.full(len(idx), 0.8)
        else:
            r = np.sqrt(1 - 2*cc*e1[idx]*e2[idx]/sig[idx]**2)
        pr = K.predict(eta[idx], b[idx], r)
        row[lab] = dict(dP12=pr['dP12'], dP1=pr['dP1'], medx=pr['medx'], rho_med=float(np.median(r)))
    out[name] = row
    print('%-18s %7d ' % (name, row['N']) + ' '.join('%s %+.5f%%' % (l, 100*row[l]['dP12']) for l in cases),
          flush=True)
json.dump(out, open(outp, 'w'), indent=1)
