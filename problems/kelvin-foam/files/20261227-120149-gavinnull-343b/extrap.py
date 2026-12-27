import json, collections, numpy as np, sys
R = collections.defaultdict(dict)
for l in open(sys.argv[1]):
    r = json.loads(l); R[r['name']][r['m']] = r['S']
for k, v in R.items():
    ms = sorted(v); m3 = ms[-3:]
    A = np.array([[1, 1/m**2, 1/m**4] for m in m3]); s = np.linalg.solve(A, [v[m] for m in m3])
    m1, m2 = ms[-2:]; h2 = (m2**2*v[m2] - m1**2*v[m1])/(m2**2 - m1**2)
    print(f'{k:8s} m={ms} S(m)={[round(v[m], 9) for m in ms]} Sinf3={s[0]:.7f} h2={h2:.7f} diff={h2-s[0]:.1e}')
