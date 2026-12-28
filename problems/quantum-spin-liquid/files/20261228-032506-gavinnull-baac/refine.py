"""High-precision ground-state energies of the 4x4 torus by mixed-precision Rayleigh-quotient refinement.
Residual and Rayleigh quotient in mpmath (60 digits) with exact rational couplings, correction solved in double
in the k=(0,0) block. Error bound: |E - rho| <= ||r||^2 / gap  (Kato-Temple type, gap from double ED).
"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "4"
import numpy as np, scipy.linalg as la, mpmath as mp
import ed_torus as T
mp.mp.dps = 60

nn, nnn = T.bonds_torus()
H1 = T.ham(nn); H2 = T.ham(nnn)
V = T.momentum_basis((0, 0)); Vr = V.real.tocsr()
ops = []
for (i, j) in nn + nnn:
    bi = (T.states >> i) & 1; bj = (T.states >> j) & 1
    sgn = np.where(bi == bj, 1, -1)
    m = np.nonzero(bi != bj)[0]
    cols = np.searchsorted(T.states, T.states[m] ^ ((1 << i) | (1 << j)))
    ops.append(((i, j) in nnn, sgn, m, cols))

INV = [np.argsort(T.TR[t]) for t in T.TR]
def kproj(v):
    s = v[INV[0]].copy()
    for p in INV[1:]: s = s + v[p]
    return s / 16

def matvec(v, g):
    w = np.array([mp.mpf(0)] * T.D, dtype=object)
    for is2, sgn, m, cols in ops:
        J = g if is2 else mp.mpf(1)
        if J == 0: continue
        w += (J / 4) * (sgn * v)
        w[m] += (J / 2) * v[cols]
    return w

for gs in (sys.argv[1:] or ["0", "2/5", "1/2", "11/20", "1"]):
    p_, q_ = (gs.split("/") + ["1"])[:2]
    g = mp.mpf(int(p_)) / int(q_)
    gd = float(g)
    Hk = (Vr.T @ (H1 + gd * H2) @ Vr).toarray()
    E, U = la.eigh(Hk)
    gap = E[1] - E[0]
    v = np.array([mp.mpf(float(x)) for x in Vr @ U[:, 0]], dtype=object)
    for it in range(5):
        v = kproj(v)
        w = matvec(v, g)
        nv = mp.fsum(v * v)
        rho = mp.fsum(v * w) / nv
        r = w - rho * v
        rn = mp.sqrt(mp.fsum(r * r) / nv)
        print("g=%s it=%d rho=%s ||r||=%s" % (gs, it, mp.nstr(rho, 50), mp.nstr(rn, 5)), flush=True)
        if rn < mp.mpf(10) ** -55: break
        rd = np.array([float(x) for x in r]) / float(mp.sqrt(nv))
        c = U[:, 1:].T @ (Vr.T @ rd)
        d = -(Vr @ (U[:, 1:] @ (c / (E[1:] - float(rho)))))
        v = v + np.array([mp.mpf(float(x)) for x in d * float(mp.sqrt(nv))], dtype=object)
    print("RESULT g=%s E0 = %s  bound |err| <= %s  (gap in k=0 block %.6f)" % (gs, mp.nstr(rho, 45), mp.nstr(rn ** 2 / mp.mpf(gap) * 1.01, 3), gap), flush=True)
