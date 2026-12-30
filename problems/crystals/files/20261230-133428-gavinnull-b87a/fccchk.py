"""Numerics: FCC tightness check with one evaluator. For direct-space cutoff R (continuum tail beyond R),
print plib's S, X(g), the FCC energy S + 2X(g) and the K=1 LP-penalised bound B at L_F.
usage: PRC=R python3 fccchk.py"""
import ctypes as C, numpy as np
from plp import lib, ptr, bound

d = 0.971230848
L = np.array([d * d, 2 * d * d, 0, 0.5, 0.5, 1.5 * d])
lib.set_lat(ptr(L))
S = lib.sval()
mq = C.c_double()
X = lib.xval(ptr(np.array([1 / 3, 1 / 3, 1 / 3])), C.byref(mq))
r = bound(L, 1, iters=120)
print('S=%.9f X(g)=%.9f S+2X(g)=%.9f  B(K=1)=%.9f  B-(S+2X(g))=%.2e' % (S, X, S + 2 * X, r[0], r[0] - S - 2 * X))
