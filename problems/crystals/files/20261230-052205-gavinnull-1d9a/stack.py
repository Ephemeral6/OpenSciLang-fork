"""Layered energies for N-step stacks over a common plane lattice P (float64).

V(r) = r^-12 - 2 r^-6, each pair once.  Plane lattice P = Z u + Z v with
a=|u|^2 <= b=|v|^2 <= c=|u-v|^2 <= a+b, u.v = m = (a+b-c)/2 >= 0, area A.
A stack is a periodic sequence of steps (p_j, h_j), j = 0..N-1 (h_j > 0).
Energy per site:
  E = -P0 + (1/A) * (1/N) sum_i sum_{n>=1} F(sigma_{i,n}, eta_{i,n}),
  sigma_{i,n} = p_i + ... + p_{i+n-1},  eta_{i,n} = h_i + ... + h_{i+n-1},
  F(s,z) = A sum_{y in P} V(sqrt(|s+y|^2+z^2)) = sum_{k in P*} f_|k|(z) cos(2 pi k.s),
  f_0(z) = pi/(5 z^10) - pi/z^4,
  f_t(z) = 2 pi [ (pi t/z)^5 K_5(2 pi t z)/120 - (pi t/z)^2 K_2(2 pi t z) ].
(Bai, PROOF.md, "Two-gap comparison".)  E_B(p,h) is the ABAB energy with steps (p,h),(-p,h).
Comparison quantity (N-step analogue of Bai's two-gap comparison):
  A*Delta_N = A*[E_stack - (1/N) sum_j E_B(p_j,h_j)]
            = sum_{n>=2} (1/N)[ sum_i F(sigma_{i,n},eta_{i,n}) - sum_j F(sigma^B_{j,n}, n h_j) ],
  sigma^B_{j,n} = p_j (n odd), 0 (n even).   (n = 1 and the in-plane terms cancel.)
"""
import numpy as np
from scipy.special import kve

NZ = 4000      # zero-mode layers summed explicitly
XCUT = 60.0    # drop frequency terms with 2 pi t z > XCUT  (e^-60 ~ 1e-26)


def plane(a, b, c):
    m = (a + b - c) / 2.0
    sa = np.sqrt(a)
    A = np.sqrt(a * b - m * m)
    u = np.array([sa, 0.0])
    v = np.array([m / sa, A / sa])
    G = np.array([u, v])                       # rows are basis vectors
    Gs = np.linalg.inv(G).T                    # rows: dual basis u*, v*  (u.u*=1)
    return u, v, A, Gs


def dual_vectors(Gs, M=10):
    I, J = np.meshgrid(np.arange(-M, M + 1), np.arange(-M, M + 1), indexing='ij')
    I = I.ravel(); J = J.ravel()
    keep = (I != 0) | (J != 0)
    K = np.outer(I[keep], Gs[0]) + np.outer(J[keep], Gs[1])
    return K


def f0(z):
    return np.pi / (5 * z**10) - np.pi / z**4


def ft(t, z):
    x = 2 * np.pi * t * z
    e = np.exp(-x)
    return 2 * np.pi * ((np.pi * t / z)**5 * kve(5, x) * e / 120 - (np.pi * t / z)**2 * kve(2, x) * e)


def Fnz(K, s, z):
    """nonzero-frequency part of F at shifts s (n,2) and heights z (n,)."""
    t = np.sqrt((K**2).sum(1))
    out = np.zeros(len(z))
    for idx in range(len(z)):
        sel = 2 * np.pi * t * z[idx] < XCUT
        if not sel.any():
            continue
        kk = K[sel]; tt = t[sel]
        out[idx] = (ft(tt, z[idx]) * np.cos(2 * np.pi * kk @ s[idx])).sum()
    return out


def windows(p, h, nmax):
    """sigma_{i,n}, eta_{i,n} for i in 0..N-1, n in 1..nmax."""
    N = len(h)
    S, Z, NN = [], [], []
    for i in range(N):
        sig = np.zeros(2); eta = 0.0
        for n in range(1, nmax + 1):
            j = (i + n - 1) % N
            sig = sig + p[j]; eta += h[j]
            S.append(sig.copy()); Z.append(eta); NN.append(n)
    return np.array(S), np.array(Z), np.array(NN)


def zero_tail_stack(h, nmin):
    """(1/N) sum_i sum_{n>=nmin} f0(eta_{i,n}) - (1/N) sum_j sum_{n>=nmin} f0(n h_j), n < NZ."""
    N = len(h); H = sum(h)
    tot = 0.0
    for i in range(N):
        pre = np.cumsum([h[(i + r) % N] for r in range(N)])     # partial sums r=1..N
        n = np.arange(nmin, NZ)
        q, r = np.divmod(n, N)
        eta = q * H + np.where(r > 0, pre[np.maximum(r - 1, 0)], 0.0)
        tot += f0(eta).sum()
    tot /= N
    n = np.arange(nmin, NZ)
    tot -= np.mean([f0(n * hj).sum() for hj in h])
    return tot


def delta(a, b, c, pf, h, nfreq=None):
    """A*Delta_N. pf: (N,2) fractional coordinates of the steps in the basis u, v."""
    u, v, A, Gs = plane(a, b, c)
    K = dual_vectors(Gs)
    h = np.asarray(h, float); N = len(h)
    p = np.asarray(pf, float) @ np.array([u, v])
    tmin = np.sqrt((K**2).sum(1)).min()
    if nfreq is None:
        nfreq = int(np.ceil(XCUT / (2 * np.pi * tmin * min(h)))) + 1
    S, Z, NN = windows(p, h, nfreq)
    m = NN >= 2
    stack = Fnz(K, S[m], Z[m]).sum() / N
    SB, ZB = [], []
    for j in range(N):
        for n in range(2, nfreq + 1):
            SB.append(p[j] if n % 2 else np.zeros(2)); ZB.append(n * h[j])
    comp = Fnz(K, np.array(SB), np.array(ZB)).sum() / N
    return stack - comp + zero_tail_stack(list(h), 2)


def margin_terms(a, b, c, pf, h):
    """S_N = (1/N) sum_i sum_{k in {u*,v*}} W(|k|, 2Hbar)(1 - cos 2 pi k.(p_i+p_{i+1})),
       D_N = (1/N) sum_j (h_j - hbar)^2.  For N=2 these are Bai's S and D^2."""
    u, v, A, Gs = plane(a, b, c)
    h = np.asarray(h, float); N = len(h); Hb = h.mean()
    p = np.asarray(pf, float) @ np.array([u, v])
    z = 2 * Hb
    Ssum = 0.0
    for k in Gs:
        t = np.linalg.norm(k)
        W = np.pi**3 * (t / z)**2 * (t * z)**-0.5 * np.exp(-2 * np.pi * t * z)
        for i in range(N):
            Ssum += W * (1 - np.cos(2 * np.pi * k @ (p[i] + p[(i + 1) % N])))
    return Ssum / N, ((h - Hb)**2).mean()


def energy(a, b, c, pf, h, R=12):
    """per-site energy of the stack via the layer formula (in-plane sum direct)."""
    u, v, A, Gs = plane(a, b, c)
    K = dual_vectors(Gs)
    h = np.asarray(h, float); N = len(h)
    p = np.asarray(pf, float) @ np.array([u, v])
    I, J = np.meshgrid(np.arange(-400, 401), np.arange(-400, 401), indexing='ij')
    Y = np.outer(I.ravel(), u) + np.outer(J.ravel(), v)
    r2 = (Y**2).sum(1); r2 = r2[r2 > 0]
    P0 = 0.5 * (2 * r2**-3 - r2**-6).sum()
    nfreq = int(np.ceil(XCUT / (2 * np.pi * np.sqrt((K**2).sum(1)).min() * min(h)))) + 1
    S, Z, NN = windows(p, h, nfreq)
    tot = Fnz(K, S, Z).sum() / N
    n = np.arange(1, NZ)
    for i in range(N):
        pre = np.cumsum([h[(i + r) % N] for r in range(N)])
        q, r = np.divmod(n, N)
        eta = q * h.sum() + np.where(r > 0, pre[np.maximum(r - 1, 0)], 0.0)
        tot += f0(eta).sum() / N
    return -P0 + tot / A


def direct_energy(a, b, c, pf, h, R=9.0):
    """3D real-space direct sum (control), cutoff radius R, no tail."""
    u, v, A, Gs = plane(a, b, c)
    h = np.asarray(h, float); N = len(h)
    p = np.asarray(pf, float) @ np.array([u, v])
    pos = [np.array([0.0, 0.0, 0.0])]
    for j in range(N - 1):
        pos.append(pos[-1] + np.array([p[j][0], p[j][1], h[j]]))
    s = sum(p); H = h.sum()
    L3 = np.array([s[0], s[1], H])
    L1 = np.array([u[0], u[1], 0.0]); L2 = np.array([v[0], v[1], 0.0])
    M1 = int(R / np.sqrt(A / np.sqrt(b))) + 3
    M3 = int(R / H) + 3
    I, J, Kk = np.meshgrid(np.arange(-M1 - 8, M1 + 9), np.arange(-M1 - 8, M1 + 9), np.arange(-M3, M3 + 1), indexing='ij')
    T = np.outer(I.ravel(), L1) + np.outer(J.ravel(), L2) + np.outer(Kk.ravel(), L3)
    E = 0.0
    for i in range(N):
        for j in range(N):
            d = T + pos[j] - pos[i]
            r2 = (d**2).sum(1)
            r2 = r2[(r2 > 1e-12) & (r2 < R * R)]
            E += (r2**-6 - 2 * r2**-3).sum()
    return E / (2 * N)
