"""Size of the Fourier corrections that n3checks.py omits (floating point, not a proof).

n3checks.py replaces every layer at height eta >= 3 by its continuum term.  By Poisson
summation over the plane lattice P (cell area A, dual lattice P*),
    sum_y (|s+y|^2+eta^2)^-s' = (1/A) sum_{k in P*} F_s'(k,eta) e^{2 pi i k.s},
    F_s'(k,eta) = 2 pi^s' / Gamma(s') (|k|/eta)^(s'-1) K_{s'-1}(2 pi |k| eta),
and the k = 0 term is the continuum term.  So the omitted part of a w-layer
(w = 2x^-3 - x^-6) has modulus <= (1/A) sum_{k != 0} [2 F_3 + F_6], and that of a
2x^-3 layer (the S terms of B) <= (1/A) sum_{k != 0} 2 F_3.  This script adds these
bounds over all omitted layers, for -E of the 3-layer stack (average over the three
starting layers) and for (1/3) sum_j B(p_j,h_j); the slack error is at most the sum.
usage: python fourier_bound.py
"""
import math
import numpy as np
from scipy.special import kv, gamma


def dual(a, b, c):
    m = (a + b - c) / 2
    A = math.sqrt(a * b - m * m)
    G = np.array([[math.sqrt(a), 0.0], [m / math.sqrt(a), A / math.sqrt(a)]])
    Gi = np.linalg.inv(G)
    I, J = np.meshgrid(np.arange(-25, 26), np.arange(-25, 26), indexing='ij')
    K = I.ravel()[:, None] * Gi[:, 0] + J.ravel()[:, None] * Gi[:, 1]
    k = np.linalg.norm(K, axis=1)
    return A, k[(k > 1e-12) & (k < 4.0)]        # |k| >= 4: K terms below e^-75 at eta >= 3


def F(s, k, eta):
    return 2 * math.pi ** s / gamma(s) * (k / eta) ** (s - 1) * kv(s - 1, 2 * math.pi * k * eta)


def layer_w(A, k, eta, signed=False):
    if signed:                                   # zero offset: all cosines equal 1
        return float(np.sum(2 * F(3, k, eta) - F(6, k, eta))) / A
    return float(np.sum(2 * F(3, k, eta) + F(6, k, eta))) / A


def layer_k3(A, k, eta):
    return float(np.sum(2 * F(3, k, eta))) / A


def bound(a, b, c, h, emax=14.0):
    A, k = dual(a, b, c)
    st = 0.0
    for i in range(3):
        eta, n = 0.0, 0
        while eta < emax:
            eta += h[(i + n) % 3]; n += 1
            if eta >= 3.0:
                st += layer_w(A, k, eta) / 3
    sb = 0.0
    for j in range(3):
        for n in range(3, 40):
            L = n * h[j]
            if L >= 3.0 and L < emax:
                sb += layer_k3(A, k, L) / 3
    return st, sb


if __name__ == '__main__':
    A, k = dual(1.0, 2.0, 3.0)
    print('rectangular a=1, b=2, zero offset, height 3: Fourier correction %.6e '
          '(direct sum minus continuum, |i|,|j|<=100: 0.027420784622434 - 0.027417679260697 = %.6e)'
          % (layer_w(A, k, 3.0, signed=True), 0.027420784622434 - 0.027417679260697))
    print('\nbounds at the configurations reported from n3checks.py (|stack part| + |B part|):')
    tri = 0.97126 ** 2
    cases = [('9R / FCC, triangular a=0.94335, h=0.793', (tri, tri, tri, [0.7929565] * 3)),
             ('(B) triangular a=0.86, h=0.793', (0.86, 0.86, 0.86, [0.793] * 3)),
             ('(B) triangular a=1.03, h=0.793', (1.03, 1.03, 1.03, [0.793] * 3)),
             ('(B) triangular a=0.94335, h=(0.62,0.62,0.90)', (tri, tri, tri, [0.62, 0.62, 0.90])),
             ('(A) random-stack minimum, slack 5.6e-5',
              (1.1629851782722476, 1.3432099925079357, 2.403869793156196, [1.3189762466865798, 1.296316509338629, 1.290303534335849])),
             ('(A) NM start 3, slack 3e-6', (0.7333, 0.7351, 1.0417, [1.1796, 1.1798, 1.1797])),
             ('(A) NM start 4, slack 4e-6', (0.7254, 1.0051, 1.0057, [1.1753, 1.1748, 1.1754])),
             ('(A) NM start 5, slack 1e-6', (0.72, 1.2083, 1.209, [1.3195, 1.3194, 1.3194]))]
    for name, (a, b, c, h) in cases:
        st, sb = bound(a, b, c, h)
        print('  %-48s %.2e + %.2e = %.2e' % (name, st, sb, st + sb))
    print('\ngrid over the class of n3checks (A): rectangular (m = 0, the worst case for the shortest')
    print('dual vector, |k| >= 1/sqrt(b)), b = 2, a in {0.72, 1.0, 1.4, 2.0}, gaps on a 0.05 grid in [0.54, 1.35]:')
    hs = np.round(np.arange(0.54, 1.3501, 0.05), 4)
    worst = (0.0, None)
    for a in (0.72, 1.0, 1.4, 2.0):
        for h0 in hs:
            for h1 in hs:
                for h2 in hs:
                    if not (h0 <= h1 and h0 <= h2):
                        continue                 # cyclic symmetry: smallest gap first
                    st, sb = bound(a, 2.0, a + 2.0, [h0, h1, h2], emax=9.0)
                    if st + sb > worst[0]:
                        worst = (st + sb, (a, h0, h1, h2))
    print('  largest bound %.2e at a, h = %s' % worst)
