"""Degree-0 (radial) body-tide kernels for density, VS and VP in the lowermost mantle.

Uses love.py from record 20261226-165712-ephemeral6-2a0b (Ephemeral6, CC BY 4.0), unchanged:
static elastic Love numbers of isotropic PREM (ocean replaced by crust), G = 6.6723e-11.
Height h above the CMB (r = 3480 km), sublayers as in record 20261227-013009-gavinnull-9748.

Parameterisations (central differences of fully re-solved Love numbers):
  rho : delta ln rho, VP and VS fixed (lambda, mu scale with rho); mass, g(r) re-computed
  vs  : delta ln VS, rho and VP fixed
  vp  : delta ln VP, rho and VS fixed
Output: JSON with per-sublayer derivatives d h2 / d(param), d k2 / d(param)
(dimensionless per unit fractional change, integrated over the sublayer), two step sizes,
finite-amplitude block tests and a fixed-moduli consistency check.
Usage: python tide_vs.py out.json
"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import love as L

H = [0, 25, 50, 75, 100, 150, 191, 200, 250, 300, 391]
RCMB = 3480e3
CUTS = [(RCMB + h*1e3, RCMB + h*1e3, 0.0) for h in H]   # zero-width windows: only force segment cuts


def run(rho=(), vs=(), vp=(), moduli_fixed=False):
    """rho/vs/vp: lists of (h1_km, h2_km, eps); factor (1+eps) on that window."""
    pert = list(CUTS) + [(RCMB + a*1e3, RCMB + b*1e3, e) for (a, b, e) in rho]
    m = L.Model(L.PREM, pert=pert, moduli_fixed=moduli_fixed)
    for key, lst in (('vs', vs), ('vp', vp)):
        for (a, b, e) in lst:
            r1, r2 = (RCMB + a*1e3)/L.A, (RCMB + b*1e3)/L.A
            for s in m.segs:
                mid = 0.5*(s['lo'] + s['hi'])
                if r1 <= mid < r2:
                    s[key] = s[key]*(1 + e)
    out = L.love(m)
    return out['h'], out['k']


def main(path):
    t0 = time.time()
    base = run()
    res = dict(base=dict(h2=base[0], k2=base[1]), H=H, kern={}, block={})
    for eps in (1e-3, 1e-4):
        K = {}
        for p in ('rho', 'vs', 'vp'):
            dh, dk = [], []
            for a, b in zip(H[:-1], H[1:]):
                plus = run(**{p: [(a, b, eps)]})
                minus = run(**{p: [(a, b, -eps)]})
                dh.append((plus[0] - minus[0])/(2*eps))
                dk.append((plus[1] - minus[1])/(2*eps))
            K[p] = dict(h2=dh, k2=dk)
        # fixed-moduli density derivative for 0-100 km (control against 2a0b)
        plus = run(rho=[(0, 100, eps)], moduli_fixed=True)
        minus = run(rho=[(0, 100, -eps)], moduli_fixed=True)
        K['rho_modfix_0_100'] = dict(h2=(plus[0]-minus[0])/(2*eps), k2=(plus[1]-minus[1])/(2*eps))
        res['kern']['%g' % eps] = K
    # finite-amplitude block tests: +1 % rho alone, VS -a % alone, and both, in 0-d km
    tests = {100: [0.0049, 0.0045], 191: [0.003168, 0.003248, 0.0045], 391: [0.0032, 0.0045]}
    for d, alist in tests.items():
        r = run(rho=[(0, d, 0.01)])
        entry = dict(rho1=[r[0]-base[0], r[1]-base[1]])
        for a in alist:
            v = run(vs=[(0, d, -a)])
            c = run(rho=[(0, d, 0.01)], vs=[(0, d, -a)])
            entry['vs-%g' % a] = [v[0]-base[0], v[1]-base[1]]
            entry['rho1+vs-%g' % a] = [c[0]-base[0], c[1]-base[1]]
        res['block'][str(d)] = entry
    res['sec'] = time.time() - t0
    with open(path, 'w') as f:
        json.dump(res, f, indent=1)
    print('done', res['sec'])


if __name__ == '__main__':
    main(sys.argv[1])
