"""S/P split of the Q slope and zeros with the alternative (GavinNull) intercepts, from vbg_result.json."""
import json, sys
import numpy as np
res = json.load(open(sys.argv[1]))
D = [res['D'][m] for m in ('1S12', '2S16', '2S17', '2S25', '3S26')]
TRAIN, TEST, C = [0, 1, 2], [3, 4], -2.3


def slope(R, part):
    out = {}
    for geo in ('391', '591'):
        u = [np.array(r['u' + geo]) for r in R]; b = [np.array(r['b']) for r in R]
        if part == 'S':
            dl = [np.array(r['dS']) for r in R]
        elif part == 'P':
            dl = [0.5 * np.array(r['dTXP']) - np.array(r['dSPP']) for r in R]
        else:
            dl = [np.array(r['dS']) + 0.5 * np.array(r['dTXP']) - np.array(r['dSPP']) for r in R]
        den = sum(u[i] @ u[i] / D[i] for i in TRAIN)
        sd = sum(u[i] @ dl[i] / D[i] for i in TRAIN) / den; sb = sum(u[i] @ b[i] / D[i] for i in TRAIN) / den
        out[geo] = float(np.mean([2 * C * ((dl[i] - sd * u[i]) @ (b[i] - sb * u[i])) / D[i] for i in TEST]))
    out['Q'] = out['591'] - out['391']
    return out


for case in ('TI', 'iso'):
    R = res[case]['responses']
    a, s, p = slope(R, 'all'), slope(R, 'S'), slope(R, 'P')
    print(case, 'Q slope total %.5f = S %.5f + P %.5f; raised slope S %.5f P %.5f' % (a['Q'], s['Q'], p['Q'], s['591'], p['591']))
    for name, fx, rs in (('stoneley-depth', -0.001991, 0.003781), ('GavinNull', -0.002045, 0.003719)):
        print('  intercepts %-15s alpha*(Q=0)=%.4f alpha(raised=0)=%.4f' % (name, -(rs - fx) / a['Q'], -rs / a['591']))
