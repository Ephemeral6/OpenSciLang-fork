"""Radial component of curl B', and fitted coefficients of the q=20 / q=38 relations (null vector of raw matrix)."""
import random, sys
import numpy as np
import sympy as sp
import mpmath as mp
sys.argv = [sys.argv[0]]
import judge as J

rad = sp.simplify(J.curl(J.Bp).dot(sp.Matrix([J.x, J.y, J.z])) / J.r)
print("radial component of curl B' =", rad)
print("div B' =", sp.simplify(J.div(J.Bp)))
print("div E  =", sp.simplify(J.div(J.E)))
rng = random.Random(2899)
for S in [('E', 'dt2E'), ('E', 'lapE'), ('B', 'dt2B'), ('B', 'lapB'), ('lapE', 'dt2E'), ('dt2B', 'lapB'),
          ('curlE', 'dtB'), ('dtE', 'curlB')]:
    M = J.build(S, rng, 'single', 1.0, 'comp3', False)
    # null vector in mpmath on the unnormalised matrix, normalised to first coefficient 1
    A = mp.matrix(M.tolist())
    U, Sv, V = mp.svd_r(A)
    k = min(range(len(S)), key=lambda i: abs(Sv[i]))
    v = [V[k, j] / V[k, 0] for j in range(len(S))]
    print("%-14s coeffs = %s" % (' + '.join(S), ', '.join(mp.nstr(c, 9) for c in v)))
