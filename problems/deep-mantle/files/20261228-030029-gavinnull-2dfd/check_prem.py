import sys
import numpy as np
sys.path.insert(0, '.')
import nm
rows = np.loadtxt(sys.argv[1], delimiter=',')
rows = rows[::-1]  # increasing radius
worst = np.zeros(6); wr = [None] * 6
prev_r = -1; seen = {}
for i, row in enumerate(rows):
    r = row[0]
    # at duplicated radius, first (deeper in increasing order) belongs to region below
    dup = np.sum(rows[:, 0] == r) > 1
    if dup:
        k = seen.get(r, 0); seen[r] = k + 1
        reg = nm.prem_region(r - 1e-6) if k == 0 else nm.prem_region(r + 1e-6)
    else:
        reg = nm.prem_region(r)
    if r == 0:
        reg = 0
    reg = min(max(reg, 0), 12)
    rho, vpv, vph, vsv, vsh, eta, Qm, Qk = nm.prem(np.array([r]), reg, iso=False, ocean=True)
    mine = np.array([rho[0], vpv[0], vph[0], vsv[0], vsh[0], eta[0]])
    d = np.abs(mine - row[2:8])
    for j in range(6):
        if d[j] > worst[j]:
            worst[j] = d[j]; wr[j] = (r, reg, mine[j], row[2 + j])
print('n rows', len(rows))
for j, nmv in enumerate(['rho', 'vpv', 'vph', 'vsv', 'vsh', 'eta']):
    print(nmv, 'max abs diff %.6f' % worst[j], wr[j])
