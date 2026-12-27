"""Reference: all close-packed stackings with period p (1 atom per layer), given by a cyclic
Hagg sign sequence (+1: A->B->C, -1: reverse). If the sum is not 0 mod 3 the third lattice
vector carries a net in-plane shift (oblique cell). Relaxed with the search code, then
rescored with the smooth lattice sum. h layers = sign changes in the cyclic sequence."""
import sys, itertools, numpy as np
sys.path.insert(0, '.')
from ljsearch import *

a1 = np.array([1, 0, 0.]); a2 = np.array([.5, np.sqrt(3) / 2, 0]); t = (a1 + a2) / 3
def build(signs, c=np.sqrt(2 / 3)):
    p = len(signs)
    lab = np.concatenate([[0], np.cumsum(signs)[:-1]])
    S = int(np.sum(signs)) % 3
    L = np.array([a1, a2, S * t + [0, 0, c * p]])
    R = np.array([(lab[k] % 3) * t + [0, 0, c * k] for k in range(p)])
    s = R @ np.linalg.inv(L)
    return L, s % 1.0

def canon(seq):
    p = len(seq); best = None
    for sg in (1, -1):
        for r in (seq, seq[::-1]):
            u0 = [sg * x for x in r]
            for k in range(p):
                u = tuple(u0[k:] + u0[:k])
                if best is None or u < best:
                    best = u
    return best

for p in map(int, sys.argv[1:]):
    seen = {}
    for seq in itertools.product((1, -1), repeat=p):
        seen.setdefault(canon(list(seq)), seq)
    for cs in sorted(seen):
        nh = sum(cs[i] != cs[(i + 1) % p] for i in range(p))
        L, s = build(np.array(cs))
        L = to_lower(L)
        Lr, sr, _ = relax(L, s, 3.0, True)
        Lr2, sr2, _ = relax(Lr, sr, 5.0, False)
        E1 = best_scale_energy_smooth(Lr2, sr2, 8, 16)
        lab = ''.join('+' if x > 0 else '-' for x in cs)
        print('p=%d %-7s h=%d/%d net_shift=%d relaxed %.9f' % (p, lab, nh, p, int(sum(cs)) % 3 != 0, E1), flush=True)
