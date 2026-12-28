"""Tables, weights, compensation variants, kernel sign changes and two-layer example from kern.json."""
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from love import REGIONS, pv, R_CMB

rows = json.load(open('kern.json'))


def get(r1, mode, dyn, G, r0=R_CMB):
    for r in rows:
        if abs(r['r0'] - r0) < 1e-9 and abs(r['r1'] - r1) < 1e-9 and r['mode'] == mode and r['dyn'] == dyn and abs(r['G'] - G) < 1e-16:
            return r
    raise KeyError((r0, r1, mode, dyn, G))


GM, GO = 6.67430e-11, 6.6723e-11
print('== coarse integrals (M2 dynamic, G=6.67430) ==')
for mode in ('fv', 'fm'):
    I = {d: get(R_CMB + d, mode, True, GM) for d in (100, 200, 391, 667, 2891)}
    for key in ('h', 'k'):
        v = {d: I[d][key] for d in I}
        print(mode, key, '0-100 %.6f 100-200 %.6f 200-391 %.6f 391-667 %.6f 0-391 %.6f 0-667 %.6f 0-2891 %.6f w100 %.6f w200 %.6f w100/667 %.6f' % (
            v[100], v[200] - v[100], v[391] - v[200], v[667] - v[391], v[391], v[667], v[2891],
            v[100] / v[391], v[200] / v[391], v[100] / v[667]))
    hf = {d: I[d]['h_fixg'] for d in I}
    print(mode, 'h_fixg w100 %.6f' % (hf[100] / hf[391]))
    print(mode, 'two-layer dh %.4e dk %.4e' % tuple(0.006 * I[100][k] - 0.002 * (I[391][k] - I[100][k]) for k in ('h', 'k')))

print('== static, compensation variants ==')
for G in (GO, GM):
    for mode in ('fv', 'fm'):
        I = {d: get(R_CMB + d, mode, False, G) for d in (100, 200, 391)}
        comps = {'mantle_to_6371': get(6371.0, mode, False, G), 'mantle_to_6346.6': get(6346.6, mode, False, G),
                 'outer_core': get(R_CMB, mode, False, G, r0=1221.5)}
        line = 'G=%g %s raw w100 h %.6f k %.6f' % (G, mode, I[100]['h'] / I[391]['h'], I[100]['k'] / I[391]['k'])
        line += ' w200 h %.6f k %.6f' % (I[200]['h'] / I[391]['h'], I[200]['k'] / I[391]['k'])
        print(line)
        for cn, C in comps.items():
            def ic(d, key):
                return I[d][key] - I[d]['mass'] / C['mass'] * C[key]
            print('   comp %-17s w100 h %.6f k %.6f  w200 h %.6f k %.6f' % (cn, ic(100, 'h') / ic(391, 'h'), ic(100, 'k') / ic(391, 'k'),
                                                                        ic(200, 'h') / ic(391, 'h'), ic(200, 'k') / ic(391, 'k')))

# ---- fine kernel (M2, fv)
def cumul(mode, key):
    ds = [0.0]; vs = [0.0]
    for r in rows:
        if r['dyn'] and r['mode'] == mode and abs(r['r0'] - R_CMB) < 1e-9 and r['r1'] - R_CMB <= 1200.0 + 1e-6 and abs(r['G'] - GM) < 1e-16:
            ds.append(r['r1'] - R_CMB); vs.append(r[key])
    o = np.argsort(ds); ds = np.array(ds)[o]; vs = np.array(vs)[o]
    _, u = np.unique(ds, return_index=True)
    ds, vs = ds[u], vs[u]
    lo = ds <= 150 + 1e-9; hi = ds >= 150 - 1e-9
    f1 = PchipInterpolator(ds[lo], vs[lo]); f2 = PchipInterpolator(ds[hi], vs[hi])
    return lambda d: np.where(np.asarray(d) <= 150, f1(np.minimum(d, 150)), f2(np.maximum(d, 150))), ds, vs


Ih, ds, vh = cumul('fv', 'h')
Ik, _, vk = cumul('fv', 'k')
# sign change of per-km kernel
Kh = np.diff(vh) / np.diff(ds); Kk = np.diff(vk) / np.diff(ds); mid = 0.5 * (ds[1:] + ds[:-1])
for nm, K in (('h', Kh), ('k', Kk)):
    i = np.where((K[:-1] < 0) & (K[1:] >= 0))[0]
    for j in i:
        z = mid[j] - K[j] * (mid[j + 1] - mid[j]) / (K[j + 1] - K[j])
        print('fv kernel %s sign change near %.2f km' % (nm, z))
# normalised kernel difference over 0-391 (1-km layers from interpolant)
x = np.linspace(0, 391, 3911)
kh = np.diff(Ih(x)) / Ih(391.0); kk = np.diff(Ik(x)) / Ik(391.0)
print('int |kh/Ih - kk/Ik| over 0-391 (0.1-km layers): %.6f' % np.sum(np.abs(kh - kk)))

# mass / MoI layer integrals (unperturbed PREM), exact Gauss quadrature
gx, gw = np.polynomial.legendre.leggauss(12)


def rho0(rkm):
    for reg in REGIONS:
        if rkm < reg[0]:
            return pv(reg[1], rkm / 6371.0) * 1000.0
    return pv(REGIONS[-1][1], rkm / 6371.0) * 1000.0


def layer_int(a_km, b_km, p):
    edges = [a_km] + [e for e in (3630.0, 5600.0) if a_km < e < b_km] + [b_km]
    s = 0.0
    for u, v in zip(edges[:-1], edges[1:]):
        r = 0.5 * (u + v) + 0.5 * (v - u) * gx
        s += 0.5 * (v - u) * 1e3 * np.sum(gw * np.array([rho0(ri) for ri in r]) * (r * 1e3)**p)
    return s

