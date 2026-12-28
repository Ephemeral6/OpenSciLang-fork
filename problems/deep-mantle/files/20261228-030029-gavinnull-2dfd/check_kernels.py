import sys, time
import numpy as np
sys.path.insert(0, '.')
import nm

CMB = 3480.0
EXTRA = [CMB + h for h in (100, 191, 200, 391, 491, 582, 591)]
modes = {(1, 11): 2347.534, (1, 12): 2555.046, (1, 13): 2766.226, (1, 14): 2975.766, (2, 15): 3240.840,
         (2, 16): 3443.445, (2, 17): 3657.406, (2, 25): 5398.204, (3, 26): 5620.473}
Btab = {(1, 11): (0.086, 0.144, 0.803), (1, 12): (0.109, 0.222, 1.125), (1, 13): (0.125, 0.299, 1.428),
        (1, 14): (0.127, 0.343, 1.533), (2, 15): (0.084, 0.353, 1.717), (2, 16): (0.161, 0.667, 2.900),
        (2, 17): (0.209, 0.906, 3.659), (2, 25): (0.728, 3.213, 8.244), (3, 26): (0.933, 4.036, 9.899)}


def get(l, f0, **kw):
    mod = nm.Model(f0 * 1e-6, mesh_kw=dict(extra=EXTRA, **kw.pop('mesh', {})), **kw)
    out = mod.solve(l, (f0 - 15) * 1e-6, (f0 + 15) * 1e-6)
    f, vec, P = min(out, key=lambda o: abs(o[0] * 1e6 - f0))
    return mod, f, mod.fields(l, vec, P)


def layer_int(mod, K, h1, h2):
    h = mod.rq_km - CMB
    m = (h > h1) & (h < h2)
    return np.sum(K[m] * mod.wq_km[m])


mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
if mode in ('conv', 'all'):
    for (n, l), f0 in [((2, 25), 5398.204), ((3, 26), 5620.473), ((1, 12), 2555.046)]:
        for mk, p in [({}, 5), ({'h_far': 10.0, 'h_near': 4.0}, 6)]:
            mod, f, fld = get(l, f0, mesh=mk, p=p)
            K = nm.kernels(mod, l, f, fld, s=2)
            print('conv', n, l, mk, p, 'f=%.4f' % (f * 1e6), 'B100,191,391=',
                  [round(0.01 * layer_int(mod, K['rho'], 0, d), 4) for d in (100, 191, 391)], flush=True)
if mode in ('fd', 'all'):
    for (n, l), f0 in [((2, 25), 5398.204), ((1, 12), 2555.046)]:
        mod, f, fld = get(l, f0)
        K0 = nm.kernels(mod, l, f, fld, s=0)
        for kind in ('rho', 'vs', 'vp'):
            for (h1, h2) in ((0, 200), (391, 591)):
                eps = 1e-4
                fs = []
                for sg in (1, -1):
                    mp = nm.Model(f, mesh_kw=dict(extra=EXTRA), pert=(CMB + h1, CMB + h2, kind, sg * eps))
                    o = mp.solve(l, f - 15e-6, f + 15e-6)
                    fs.append(min(o, key=lambda q: abs(q[0] - f))[0])
                fd = (fs[0] - fs[1]) / (2 * eps) * 1e6
                pr = layer_int(mod, K0[kind], h1, h2)
                print('fd', n, l, kind, h1, h2, 'FD=%.6f kernel=%.6f ratio=%.6f' % (fd, pr, pr / fd), flush=True)
if mode in ('btab', 'all'):
    for (n, l), f0 in modes.items():
        mod, f, fld = get(l, f0)
        K = nm.kernels(mod, l, f, fld, s=2)
        mine = [0.01 * layer_int(mod, K['rho'], 0, d) for d in (100, 191, 391)]
        print('btab', n, l, 'f=%.3f' % (f * 1e6), 'mine', [round(x, 4) for x in mine], 'tab', Btab[(n, l)],
              'ratio', [round(a / b, 4) for a, b in zip(mine, Btab[(n, l)])], flush=True)
