"""Further checks with judge.py: seed-2899 divE norm, lambda sweep, supplement alphabet, Table 2."""
import random, sys
import numpy as np
import mpmath as mp
sys.argv = [sys.argv[0]]
import judge as J

# (a) seed 2899, first five sample points (draw order theta, phi, R, t as in the supplement's samplePoints)
rng = random.Random(2899)
pts = [J.sample(rng) for _ in range(5)]
col = [J.FS['divE'](*p, mp.mpf(100)) for p in pts]
nrm = mp.sqrt(sum(v * v for v in col))
print("seed 2899 first-5 divE column norm = %s ; 1e-30/norm = %s" % (mp.nstr(nrm, 10), mp.nstr(mp.mpf('1e-30') / nrm, 6)))

# (b) lambda sweep on those same five points: divE singleton (zero test) and curlE + dtB (2-term, 10 points)
rng = random.Random(2899)
pts10 = [J.sample(rng) for _ in range(10)]
for lam in (1, 10, 50, 62, 63, 100, 1000):
    nd = lam * nrm
    zeroed = nd < mp.mpf('1e-30')
    M = np.array([[float(lam * J.FV['curlE'](*p, mp.mpf(100))[j]), float(J.FV['dtB'](*p, mp.mpf(100))[j])]
                  for p in pts10 for j in range(3)])
    ok, ratio = J.judge(M)
    _, _, Vt = np.linalg.svd(M)
    v = Vt[-1] / Vt[-1][0]
    print("lam=%5d divE=0 accepted=%s ; curlE+k dtB accepted=%s ratio=%.2e k=%.7e" % (lam, zeroed, ok, ratio, v[1]))

# (c) supplement alphabet (Maxwell.jl vectorAlph costs, no E/B), MAX_COMP 26, single omega
CODE = {k: (cst, J.VEC[k][1]) for k, cst in
        [('dtE', 4), ('dtB', 4), ('curlE', 7), ('curlB', 7), ('dt2E', 7), ('dt2B', 7), ('lapE', 19), ('lapB', 19)]}
for seed in (2899, 1, 7):
    print("supplement alphabet, single omega=100, seed", seed)
    J.search(CODE, random.Random(seed), 'single', 1.0, 'comp1', False, 26)

# (e) Table 2 consistency with Eq. (6)-(7): E.theta_hat, B'.phi_hat, |E|/sin(theta)
T2 = [(0.905, 0.997, (2.713, 3.455, -6.793), (-6.363, 4.996, 0)),
      (2.767, 2.908, (2.018, -0.794, -0.516), (-0.816, -2.074, 0)),
      (4.631, 0.291, (-0.214, -2.639, -0.793), (2.754, -0.224, 0)),
      (5.597, 3.051, (-0.666, 0.546, -0.078), (0.548, 0.669, 0)),
      (0.468, 2.369, (-4.299, -2.170, -4.690), (-3.029, 6.001, 0))]
for phi, th, E, B in T2:
    E, B = np.array(E), np.array(B)
    that = np.array([np.cos(th) * np.cos(phi), np.cos(th) * np.sin(phi), -np.sin(th)])
    phat = np.array([-np.sin(phi), np.cos(phi), 0.0])
    print("Table2 phi=%.3f th=%.3f  E.th=%.4g  B.ph=%.4g  |E|/sin=%.4g |B|/sin=%.4g" %
          (phi, th, E @ that, B @ phat, np.linalg.norm(E) / np.sin(th), np.linalg.norm(B) / np.sin(th)))
