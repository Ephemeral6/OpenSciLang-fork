# Sensitivity of the crossover to scaling of the S- and P-velocity responses (uses saved vbg output)
import sys, json, numpy as np
V = json.load(open(sys.argv[1])); B = json.load(open(sys.argv[2]))
TRAIN = ['1S12', '2S16', '2S17']; TEST = ['2S25', '3S26']; ALL = TRAIN + TEST
L2 = np.array(V['L2']); D = V['D']; R = {m: {k: np.array(v) for k, v in V['resp'][m].items()} for m in ALL}
E = [0, 100, 191, 200, 391, 491, 582, 591]
def Bi(m, a, b): return 100 * sum(B[m]['B2_mine'][i] for i in range(7) if E[i] >= a and E[i + 1] <= b)
def slope(d, u, dv, c=-2.3):
    k = {m: Bi(m, d, u) * L2 for m in ALL}; b = {m: Bi(m, 0, d) * L2 for m in ALL}
    def P(v):
        be = sum(k[m] @ v[m] / D[m] for m in TRAIN) / sum(k[m] @ k[m] / D[m] for m in TRAIN)
        return {m: v[m] - be * k[m] for m in TEST}
    Pb, Pd = P(b), P(dv)
    return np.mean([2 * c * Pd[m] @ Pb[m] / D[m] for m in TEST])
def zeros(fs=1.0, fp=1.0, ratio=0.5, modes_scale=None):
    dv = {m: fs * (R[m]['S_TX'] - R[m]['S_SP']) + fp * (ratio * R[m]['P_TXunit'] - R[m]['P_SP']) for m in ALL}
    if modes_scale: dv = {m: dv[m] * modes_scale.get(m, 1) for m in ALL}
    sf, sr = slope(200, 391, dv), slope(200, 591, dv)
    return 0.005772 / -(sr - sf), 0.003781 / -sr
print('base', np.round(zeros(), 4))
for fs, fp in [(1.05, 1), (0.95, 1), (1, 1.1), (1, 0.9)]:
    print(f'S x{fs} P x{fp}:', np.round(zeros(fs, fp), 4))
for m in ALL:
    print(f'{m} response x1.05:', np.round(zeros(modes_scale={m: 1.05}), 4))
# contributions: S only / P only
dvS = {m: R[m]['S_TX'] - R[m]['S_SP'] for m in ALL}; dvP = {m: 0.5 * R[m]['P_TXunit'] - R[m]['P_SP'] for m in ALL}
for name, dv in (('S part', dvS), ('P part', dvP)):
    print(name, 'Q slope', round(slope(200, 591, dv) - slope(200, 391, dv), 6), 'raised slope', round(slope(200, 591, dv), 6))
