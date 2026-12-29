"""Locate the count constant K0 at which the capped dual ceiling crosses the HCP energy (floating point only).

E(K0) is convex and non-increasing in K0 (parametric right-hand side); Newton steps use the LP dual of the
envelope row.  The value used is Ecert = E/(1 + viol), the LP value after scaling the measure so that F >= 0 holds
on the fine k grid.
usage: python boundary.py --env "0:1.10:1" [--K 10] [--R 8] [--h 0.02] [--steps 6] --out b.json
"""
import argparse, json
import numpy as np
import capmap as cm

TARGET = -8.6110704593713856   # standard HCP minimum (lj-hcp-profile)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--env', required=True); ap.add_argument('--K', type=float, default=10.0)
    ap.add_argument('--R', type=float, default=8.0); ap.add_argument('--h', type=float, default=0.02)
    ap.add_argument('--rmin', type=float, default=0.85); ap.add_argument('--R1', type=float); ap.add_argument('--h2', type=float); ap.add_argument('--shells', default='0.85:1.75:0.0025')
    ap.add_argument('--eta', type=float, default=1e-4); ap.add_argument('--steps', type=int, default=6)
    ap.add_argument('--rounds', type=int, default=8); ap.add_argument('--kstep', type=float, default=0.01)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    env = cm.parse_env(a.env); shells = tuple(map(float, a.shells.split(':')))
    log = lambda *s: print(*s, flush=True)
    hist = []; K0 = a.K; ks = None
    for step in range(a.steps):
        r = cm.solve(env, K0, R=a.R, h=a.h, rmin=a.rmin, shells=shells, eta=a.eta, rounds=a.rounds,
                     kstep=a.kstep, ks0=ks, log=log, R1=a.R1, h2=a.h2)
        ks = r['ks']
        hist.append(dict(K0=K0, E=r['E'], Ecert=r['Ecert'], viol=r['viol'], mu=r['mu'], envmass=r['envmass']))
        log(f'STEP env={a.env} R={a.R} K0={K0:.6f} E={r["E"]:.8f} Ecert={r["Ecert"]:.8f} viol={r["viol"]:.1e} mu={r["mu"]:.6f}')
        json.dump(dict(env=env, R=a.R, h=a.h, hist=hist), open(a.out, 'w'), indent=1)
        if K0 == 0 and r['Ecert'] < TARGET: log('OBSTRUCTED for every K0 >= 0'); break
        if abs(r['Ecert'] - TARGET) < 1e-3 or r['mu'] > -1e-6: break
        K0 = max(0.0, K0 + (TARGET - r['Ecert'])/r['mu'])
    log('DONE')
