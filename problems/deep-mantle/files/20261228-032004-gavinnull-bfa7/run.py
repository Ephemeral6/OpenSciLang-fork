import sys, json, os, time
import numpy as np
from nm import Model, RC, TU
from kern import response

# (n, l, frequency guess in uHz) -- guesses are Koelemeijer et al. 2013 Table 2 PREM values (2S17: FrosPy 3657.42)
MODES = [(1, 11, 2347.58), (1, 12, 2555.09), (1, 13, 2766.28), (1, 14, 2975.83), (2, 15, 3240.91),
         (2, 16, 3443.51), (2, 17, 3657.42), (2, 25, 5398.30), (3, 26, 5620.57)]
mode = sys.argv[1] if len(sys.argv) > 1 else 'main'
p = int(os.environ.get('P', '6')); hf = float(os.environ.get('HF', '8')); hm = float(os.environ.get('HM', '25'))
D = [100.0, 200.0, 391.0]

def label(n, l): return f'{n}S{l}'

if mode == 'sanity':
    m = Model(p=p, hfine=hf, hmid=hm)
    for (l, g) in [(2, 309.3), (3, 468.6), (10, 1722.0)]:
        om, x, nus = m.solve(l, g, nev=6)
        print(l, om / (2 * np.pi * TU) * 1e6, np.sort(nus)[:6])
elif mode == 'main':
    m = Model(p=p, hfine=hf, hmid=hm)
    res = {}
    for (n, l, g) in MODES:
        t = time.time()
        om, x, nus = m.solve(l, g, nev=6)
        nu = om / (2 * np.pi * TU) * 1e6
        r2 = response(m, x, l, om, 2, D)
        r0 = response(m, x, l, om, 0, D)
        res[label(n, l)] = dict(nu=nu, neighbors=sorted(nus.tolist()),
            B2={d: r2[d]['B_disp'] for d in D}, B2f={d: r2[d]['B_frozen'] for d in D},
            B0={d: r0[d]['B_disp'] for d in D}, gaunt2=r2['gaunt'],
            rayleigh=[r2['V2_over_T2'], r2['om2']])
        B = res[label(n, l)]['B2']
        print(label(n, l), f'nu={nu:.5f}', ' '.join(f'B{int(d)}={B[d]:.4f}' for d in D),
              f'w100={B[100.0]/B[391.0]:.7f} w200={B[200.0]/B[391.0]:.7f}',
              f'disp/frozen={B[391.0]/res[label(n,l)]["B2f"][391.0]:.6f}', f'{time.time()-t:.1f}s', flush=True)
    json.dump(res, open(f'main_p{p}_h{hf:g}_{hm:g}_ti{os.environ.get("TI","1")}.json', 'w'), indent=1)
elif mode == 'ctrl':
    # negative control: fixed moduli instead of fixed velocities (1S11)
    m = Model(p=p, hfine=hf, hmid=hm)
    om, x, _ = m.solve(11, 2347.58)
    r = response(m, x, 11, om, 2, D, fixed_moduli=True)
    print('1S11 fixed moduli', ' '.join(f'B{int(d)}={r[d]["B_disp"]:.4f}' for d in D), f'w100={r[100.0]["B_disp"]/r[391.0]["B_disp"]:.5f}')
elif mode == 'fd':
    # s=0 check: scale rho, moduli by (1+eps) in [RC, RC+d], recompute everything
    eps = float(os.environ.get('EPS', '1e-4')); sel = os.environ.get('SEL', '1S11,2S15,2S25').split(',')
    m0 = Model(p=p, hfine=hf, hmid=hm)
    for (n, l, g) in MODES:
        if label(n, l) not in sel: continue
        om, x, _ = m0.solve(l, g)
        r0 = response(m0, x, l, om, 0, D)
        line = [label(n, l)]
        for d in D:
            f = {}
            for sgn in (+1, -1):
                sc = lambda r, reg, d=d, sgn=sgn: np.where((r >= RC) & (r <= RC + d) & (reg >= 2), 1 + sgn * eps, 1.0)
                m = Model(p=p, hfine=hf, hmid=hm, scale=sc)
                omx, xx, _ = m.solve(l, om / (2 * np.pi * TU) * 1e6)
                f[sgn] = omx / (2 * np.pi * TU) * 1e6
                ov = abs(xx @ (m0.last['M'] @ x)) / np.sqrt((xx @ (m0.last['M'] @ xx)) * (x @ (m0.last['M'] @ x)))
            # uniform fraction eps = Y00 coefficient eps*sqrt(4 pi); B0 = dnu/(coef * gaunt) = dnu/eps
            fd = (f[1] - f[-1]) / (2 * eps)
            line.append(f'd={d:g}: kernel={r0[d]["B_disp"]:.6f} fd={fd:.6f} rel={(r0[d]["B_disp"]/fd-1):.2e} ov={ov:.8f}')
        print(' | '.join(line), flush=True)
