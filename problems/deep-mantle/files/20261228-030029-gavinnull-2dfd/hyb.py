"""Hybrid test: isotropic-PREM velocity responses combined with TI-PREM density responses."""
import json, sys
import numpy as np
res = json.load(open(sys.argv[1]))
D = [res['D'][m] for m in ('1S12', '2S16', '2S17', '2S25', '3S26')]
TRAIN, TEST, C = [0, 1, 2], [3, 4], -2.3
Q0, IR, IF = 0.003781 + 0.001991, 0.003781, -0.001991


def slopes(dens, vel, ratio=0.5):
    out = {}
    for geo in ('391', '591'):
        u = [np.array(r['u' + geo]) for r in dens]; b = [np.array(r['b']) for r in dens]
        dl = [np.array(r['dS']) + ratio * np.array(r['dTXP']) - np.array(r['dSPP']) for r in vel]
        den = sum(u[i] @ u[i] / D[i] for i in TRAIN)
        sd = sum(u[i] @ dl[i] / D[i] for i in TRAIN) / den; sb = sum(u[i] @ b[i] / D[i] for i in TRAIN) / den
        out[geo] = float(np.mean([2 * C * ((dl[i] - sd * u[i]) @ (b[i] - sb * u[i])) / D[i] for i in TEST]))
    out['Q'] = out['591'] - out['391']
    return out


for name, dens, vel in [('TI dens + TI vel', 'TI', 'TI'), ('iso dens + iso vel', 'iso', 'iso'),
                        ('TI dens + iso vel', 'TI', 'iso'), ('iso dens + TI vel', 'iso', 'TI')]:
    dR, vR = res[dens]['responses'], res[vel]['responses']
    s = slopes(dR, vR)
    q = lambda ratio: Q0 + 0.3 * slopes(dR, vR, ratio)['Q']
    rat = -q(0) / (q(1) - q(0))
    print('%-20s slope fixed=%.6f raised=%.6f Q=%.6f alpha*=%.4f alpha(raised=0)=%.4f Q(0.3)=%.6f ratio*=%.4f'
          % (name, s['391'], s['591'], s['Q'], -Q0 / s['Q'], -IR / s['591'], Q0 + 0.3 * s['Q'], rat))
