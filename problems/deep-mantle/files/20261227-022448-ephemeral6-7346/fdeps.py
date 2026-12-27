# s=0 control: central differences at several step sizes vs the quadrature response (dispersion off)
import sys, json, os, numpy as np, dkern as D, modes as M
hc = float(os.environ.get('HCMB', 8)); hm = float(os.environ.get('HM', 25))
els = D.mesh(hc, hm); out = {}
for name, l, f0 in [D.MODES[0], D.MODES[5], D.MODES[7]]:
    E = M.Earth(els); f = E.solve(l, f0, disp=False)
    E.moduli = lambda om, disp=None, E=E: M.Earth.moduli(E, om, False)
    for h1, h2 in [(0, 100), (0, 391)]:
        r1, r2 = (D.RC + h1) * 1e3, (D.RC + h2) * 1e3
        B0 = D.response(E, 0, h1, h2)['B']
        row = {'s0': B0}
        for eps in (1e-3, 4e-3):
            fd = {}
            for sg in (1, -1):
                E2 = M.Earth(els); m = (E2.r >= r1) & (E2.r <= r2)
                E2.g = D.gravity_pert(E2, r1, r2, sg * eps)
                E2.rho = np.where(m, E2.rho * (1 + sg * eps), E2.rho)
                fd[sg] = E2.solve(l, f, disp=False, iters=2, win=0.01)
            row['fd_%g' % eps] = (fd[1] - fd[-1]) / (2 * eps)
        row['richardson'] = (16 * row['fd_0.001'] - row['fd_0.004']) / 15
        row['rel'] = B0 / row['richardson'] - 1
        out['%s_%d-%d' % (name, h1, h2)] = row
        print(name, h1, h2, json.dumps(row), flush=True)
json.dump(out, open('fdeps_%s.json' % os.environ.get('TAG', 'coarse'), 'w'), indent=1)
