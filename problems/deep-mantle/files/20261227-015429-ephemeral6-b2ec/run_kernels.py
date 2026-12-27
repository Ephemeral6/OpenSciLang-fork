# usage: [TI=1] [NODISP=1] python run_kernels.py out.json [h_cmb_km h_mantle_km]   (TI=1: PREM transverse isotropy 6151-6346.6 km; NODISP=1: no physical dispersion)
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, modes as M
# usage: run_kernels.py out.json [h_cmb h_m]
out = sys.argv[1]
h = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (8.0, 25.0)
MODES = [('1S12', 12, 2555.09), ('2S16', 16, 3443.51), ('2S17', 17, 3657.4), ('2S25', 25, 5398.30), ('3S26', 26, 5620.57)]
els = M.mesh(h_cmb=h[0], h_m=h[1])
res = {'mesh': [h[0], h[1], len(els)]}
for name, l, f in MODES:
    t = time.time()
    E = M.Earth(els); fr = E.solve(l, f, win=0.01)
    Kb2, Ka2, g2 = M.kernels(E, 2); Kb0, Ka0, g0 = M.kernels(E, 0)
    mant = (E.r > 3480e3) & (E.r < 6346.6e3)
    # s=0 finite difference: uniform dln vs = eps (and separately dln vp) in mantle, rho fixed,
    # dispersion frozen at the mode frequency (same omega in moduli)
    eps = 1e-4; fd = {}
    for which in ('vs', 'vp'):
        df = []
        for sg in (1, -1):
            pert = (lambda r, k, sg=sg, which=which: ((sg * eps if which == 'vs' else 0.0) * ((r > 3480e3) & (r < 6346.6e3)),
                                                       (sg * eps if which == 'vp' else 0.0) * ((r > 3480e3) & (r < 6346.6e3))))
            Ep = M.Earth(els, pert)
            K, Mm, iu = Ep.assemble(l, E.omega)
            om2 = np.linalg.eigvalsh(np.linalg.solve(np.linalg.cholesky(Mm), np.linalg.solve(np.linalg.cholesky(Mm), K).T))
            df.append(np.sqrt(om2[np.argmin(abs(om2 - E.omega**2))]) / (2 * np.pi) * 1e6)
        fd[which] = (df[0] - df[1]) / (2 * eps)
    # frequency with dispersion frozen at final omega (for FD reference)
    q0 = {'vs': float(np.sum((Kb0 * E.w)[mant]) * g0 * np.sqrt(4 * np.pi)),
          'vp': float(np.sum((Ka0 * E.w)[mant]) * g0 * np.sqrt(4 * np.pi))}
    res[name] = {'f': fr, 'ke_frac_3180_3780': E.frac, 'gamma2': g2,
                 'r_km': (E.r[mant] / 1e3).tolist(), 'w_m': E.w[mant].tolist(),
                 'Kb2': Kb2[mant].tolist(), 'Ka2': Ka2[mant].tolist(),
                 's0_quad': q0, 's0_fd': fd}
    print(name, round(fr, 3), 'frac', round(E.frac, 3), 's0 quad', {k: round(v, 3) for k, v in q0.items()},
          'fd', {k: round(v, 3) for k, v in fd.items()}, round(time.time() - t), 's', flush=True)
json.dump(res, open(out, 'w'))
