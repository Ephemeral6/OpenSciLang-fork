# kZ median change near eta=0.5 (d=100 pc, n=3)
import numpy as np
import plxcheck as P
rng = np.random.default_rng(404)
parts = [P.draw(1_000_000, 100, rng) for _ in range(4)]
D = {k: np.concatenate([p[k] for p in parts]) for k in ('s', 'r', 'dv', 'n1', 'n2', 'V', 'd2', 'z')}
D['d1'] = 100 * P.PC
O, _ = P.analyse(D, 100, [], rng)
n = len(D['s']); plx1 = 1000 * P.PC / D['d1']; plx2 = 1000 * P.PC / D['d2']
for eta in [0.3, 0.4, 0.5, 0.55]:
    sg = 1000 * (20e3 / P.PC) / (100**2 * np.sqrt(2) * eta)
    k = np.abs(plx1 - plx2 + sg * rng.standard_normal(n) - sg * rng.standard_normal(n)) < 3 * np.sqrt(2) * sg
    print(f'eta={eta} sig={sg:.4f} keep={k.mean():.4f} dkZ={100 * (np.median(O["kZ"][k]) / np.median(O["kZ"]) - 1):+.2f}%')
