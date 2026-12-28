"""(1) Evaluate the record's published twin profiles (twins.txt data) with my own solver.
(2) Own spheroidal-mode eigenfrequencies (degree 11, 26) on reference and twin spheres."""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import love as LV
from love import Model, love, _solid_rhs, _fluid_dyn_rhs, R_ICB, R_CMB

LV.RT = dict(rtol=1e-12, atol=1e-18, method='DOP853')
OM = 2 * np.pi * 1.93227362 / 86400.0
RC = R_CMB


def surf_det(mod, n, omega_si, r0_km):
    RT = LV.RT
    L = n * (n + 1); w2 = (omega_si * mod.T)**2
    edges = [e for e in mod.edges if e > r0_km]
    r0 = r0_km / 6371.0
    reg = mod.region(r0_km); fac = mod.factor(r0_km)
    rho, _, lam, mu = mod.props(r0_km, reg, fac)
    s1 = [n * r0**(n - 1), 2 * mu * n * (n - 1) * r0**(n - 2), r0**(n - 1), 2 * mu * (n - 1) * r0**(n - 2), 0, 0]
    s1[5] = 4 * np.pi * rho * s1[0]
    s2 = [r0**(n + 1), lam * (n + 3) * r0**n + 2 * mu * (n + 1) * r0**n, 0, mu * r0**n, 0, 4 * np.pi * rho * r0**(n + 1)]
    s3 = [0, 0, 0, 0, r0**n, n * r0**(n - 1)]
    sc = [1 / np.linalg.norm(s) for s in (s1, s2, s3)]
    Y = np.array([v * sc[0] for v in s1] + [v * sc[1] for v in s2] + [v * sc[2] for v in s3] + [4 / 3 * np.pi * r0**3 * rho])
    rprev = r0
    for e in edges:
        if e > R_ICB:
            break
        mid = 0.5 * (rprev * 6371 + e)
        Y = solve_ivp(_solid_rhs, (rprev, e / 6371.0), Y, args=(mod, mod.region(mid), mod.factor(mid), L, w2, 3), **RT).y[:, -1]
        rprev = e / 6371.0
    m = Y[-1]
    Ym = Y[:-1].reshape(3, 6).T
    y4 = Ym[3]
    C = np.array([[y4[1], y4[2]], [-y4[0], 0], [0, -y4[0]]])  # deterministic null space of y4
    yb = Ym @ C
    Yc = np.concatenate([yb[[0, 1, 4, 5], 0], yb[[0, 1, 4, 5], 1], [m]])
    for e in edges:
        if e <= R_ICB or e > R_CMB:
            continue
        mid = 0.5 * (rprev * 6371 + e)
        Yc = solve_ivp(_fluid_dyn_rhs, (rprev, e / 6371.0), Yc, args=(mod, mod.region(mid), mod.factor(mid), L, w2, 2), **RT).y[:, -1]
        rprev = e / 6371.0
    m = Yc[-1]
    a1, a2 = Yc[0:4], Yc[4:8]
    Y = np.array([a1[0], a1[1], 0, 0, a1[2], a1[3], a2[0], a2[1], 0, 0, a2[2], a2[3], 0, 0, 1e-6, 0, 0, 0, m])
    for e in edges:
        if e <= R_CMB:
            continue
        mid = 0.5 * (rprev * 6371 + e)
        Y = solve_ivp(_solid_rhs, (rprev, e / 6371.0), Y, args=(mod, mod.region(mid), mod.factor(mid), L, w2, 3), **RT).y[:, -1]
        rprev = e / 6371.0
    Ym = Y[:-1].reshape(3, 6).T
    M = np.vstack([Ym[1], Ym[3], Ym[5] + (n + 1) * Ym[4]])
    return np.linalg.det(M)


def roots(mod, n, f_lo, f_hi, r0_km, npts=40):
    fs = np.linspace(f_lo, f_hi, npts) * 1e-6
    d = [surf_det(mod, n, 2 * np.pi * f, r0_km) for f in fs]
    out = []
    for i in range(npts - 1):
        if d[i] * d[i + 1] < 0:
            out.append(brentq(lambda f: surf_det(mod, n, 2 * np.pi * f, r0_km), fs[i], fs[i + 1], xtol=1e-14, rtol=1e-15) * 1e6)
    return out


def rec_profile(edges, pct, sign):
    return [(RC + a, RC + b, 1 + sign * p / 100.0) for a, b, p in zip(edges[:-1], edges[1:], pct)]


REC = {  # from the record's twins.txt (data, rounded as printed)
    391: ([0, 100, 150, 200, 250, 300, 391], [0.075, -0.5745287660601538845745, 0.5741596865870101324929, -0.1837446758242056190245, 0.09095421364702589286964, -0.031275]),
    667: ([0, 100, 138, 196, 370, 578, 667], [0.2, -0.5964437281898631612002, 0.5944317717759631599932, -0.5789234255331320826792, 0.5829766775027471655296, -0.59]),
    1050: ([0, 100, 370, 701, 955, 1050], [0.6, -0.5991802407396054824896, 0.5993424552820132562945, -0.5985279917164502346513, 0.5803304430507382490684]),
}

if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'rec':
        r0 = love(Model(), omega_si=OM)
        print('ref h=%.12f k=%.12f l=%.12f' % (r0['h'], r0['k'], r0['l']))
        for H, (e, p) in REC.items():
            rp = love(Model(rec_profile(e, p, 1), 'fv'), omega_si=OM)
            rm = love(Model(rec_profile(e, p, -1), 'fv'), omega_si=OM)
            print('record twin H=%d: plus h=%.12f k=%.12f | minus h=%.12f k=%.12f | dh=%.2e dk=%.2e dl=%.3e mass rel %.2e' % (
                H, rp['h'], rp['k'], rm['h'], rm['k'], rp['h'] - rm['h'], rp['k'] - rm['k'], rp['l'] - rm['l'], (rp['mass'] - r0['mass']) / r0['mass']))
            sys.stdout.flush()
    else:
        n = int(sys.argv[2]); flo, fhi = float(sys.argv[3]), float(sys.argv[4]); r0km = float(sys.argv[5])
        H = int(what)
        res = {}
        for nm, mod in (('ref', Model()), ('plus', Model(rec_profile(*REC[H], 1), 'fv')), ('minus', Model(rec_profile(*REC[H], -1), 'fv'))):
            res[nm] = roots(mod, n, flo, fhi, r0km)
            print(H, n, nm, ['%.6f' % f for f in res[nm]]); sys.stdout.flush()
        if len(res['plus']) == 1 and len(res['minus']) == 1:
            print('RESULT H=%d n=%d plus-minus = %+.6f uHz' % (H, n, res['plus'][0] - res['minus'][0]))
