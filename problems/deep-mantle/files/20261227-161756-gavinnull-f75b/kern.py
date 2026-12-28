"""Cumulative density sensitivities I_X(d)=d X / d(dlnrho on [CMB, CMB+d]) by
central finite differences with full recomputation (mass, gravity, Love numbers)."""
import sys, json
import numpy as np
from multiprocessing import Pool
from love import Model, love, R_CMB, R_ICB

OM = 2 * np.pi * 1.93227362 / 86400.0
EPS = 1e-4


def deriv(args):
    r0, r1, mode, dyn, G = args
    res = {}
    for s in (+1, -1):
        md = Model(shells=[(r0, r1, np.exp(s * EPS))], mode=mode, G=G)
        res[s] = love(md, omega_si=OM if dyn else 0.0)
    g0 = love(Model(G=G), omega_si=OM if dyn else 0.0)['gsurf']
    out = {}
    for key in ('h', 'k', 'l', 'mass'):
        out[key] = (res[1][key] - res[-1][key]) / (2 * EPS)
    # h with surface gravity held at reference value
    hf = [res[s]['h'] * g0 / res[s]['gsurf'] for s in (1, -1)]
    out['h_fixg'] = (hf[0] - hf[1]) / (2 * EPS)
    return (r0, r1, mode, dyn, G), out


if __name__ == '__main__':
    tasks = []
    coarse = [100, 200, 391, 667, 2891]
    for mode in ('fv', 'fm'):
        for dyn, G in ((True, 6.67430e-11), (False, 6.6723e-11), (False, 6.67430e-11)):
            for d in coarse:
                tasks.append((R_CMB, R_CMB + d, mode, dyn, G))
            tasks.append((R_CMB, 6346.6, mode, dyn, G))
            tasks.append((R_ICB, R_CMB, mode, dyn, G))
    fine = list(np.arange(5, 1205, 5.0))
    for mode in ('fv', 'fm'):
        for d in fine:
            tasks.append((R_CMB, R_CMB + d, mode, True, 6.67430e-11))
    with Pool(16) as p:
        out = p.map(deriv, tasks, chunksize=4)
    rows = [dict(r0=k[0], r1=k[1], mode=k[2], dyn=k[3], G=k[4], **v) for k, v in out]
    json.dump(rows, open('kern.json', 'w'), indent=0)
    print('done', len(rows))
