"""Additional independent checks (same conventions as lswt_indep.py).
- full m(g) table and E/N = -2 S^2 (1-g) + (1/2)<w - A> (dimensional w, A = 4 S J1 * dimensionless);
- convergence of Duffy+GL near g -> 1/2 vs dblquad;
- zeros for S = 1, 3/2, 2 (delta(g) = S - m is S-independent);
- plain 400x400 midpoint grid at g=0;
- real-space LSWT on L x L tori from the bond list and classical spin frames (no A_k/B_k used),
  ground-state <a^dag a> from the x/p covariance, compared with the k-sum of A_k, B_k;
  negative control: formula with the sign of gamma2 flipped.
"""
import numpy as np
from scipy.integrate import dblquad
from scipy.optimize import brentq


def AB(kx, ky, g, h=0.0, flip=False):
    c2 = np.cos(kx) * np.cos(ky)
    if flip:
        c2 = -c2
    A = 1.0 - g * (1.0 - c2) + h
    B = 0.5 * (np.cos(kx) + np.cos(ky))
    return A, B


def duffy_gl(fun, n):
    x, w = np.polynomial.legendre.leggauss(n)
    u = 0.5 * (x + 1.0); wu = 0.5 * w
    U, V = np.meshgrid(u, u, indexing="ij")
    W = np.outer(wu, wu)
    return 2.0 * np.sum(W * U * fun(np.pi * U * (1.0 - V), np.pi * U * V))


def delta(g, n=320):
    def fun(kx, ky):
        A, B = AB(kx, ky, g)
        return A / np.sqrt(A * A - B * B)
    return 0.5 * (duffy_gl(fun, n) - 1.0)


def delta_dbl(g):
    def fun(v, u):
        A, B = AB(np.pi * u * (1 - v), np.pi * u * v, g)
        return u * A / np.sqrt(A * A - B * B)
    val, _ = dblquad(fun, 0, 1, 0, 1, epsabs=1e-12, epsrel=1e-12)
    return 0.5 * (2 * val - 1.0)


def energy(g, S=0.5, n=320):
    def fun(kx, ky):
        A, B = AB(kx, ky, g)
        return np.sqrt(A * A - B * B) - A
    return -2 * S * S * (1 - g) + 0.5 * 4 * S * duffy_gl(fun, n)


def realspace_delta(L, g, h, S=0.5, dup_bond=False):
    N = L * L
    idx = lambda x, y: (x % L) + L * (y % L)
    # classical Neel along z; sublattice B rotated by pi about x
    n_, e1_, e2_ = [], [], []
    for y in range(L):
        for x in range(L):
            s = 1 if (x + y) % 2 == 0 else -1
            n_.append(np.array([0, 0, s], float)); e1_.append(np.array([1, 0, 0], float))
            e2_.append(np.array([0, s, 0], float))
    u = [e1_[i] - 1j * e2_[i] for i in range(N)]
    bonds = []
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            bonds += [(i, idx(x + 1, y), 1.0), (i, idx(x, y + 1), 1.0),
                      (i, idx(x + 1, y + 1), g), (i, idx(x + 1, y - 1), g)]
    if dup_bond:
        bonds.append(bonds[0])
    A = np.zeros((N, N), complex); B = np.zeros((N, N), complex)
    for i, j, J in bonds:
        nn = n_[i] @ n_[j]
        A[i, i] += -J * S * nn; A[j, j] += -J * S * nn
        A[i, j] += J * S / 2 * (np.conj(u[i]) @ u[j]); A[j, i] += J * S / 2 * (np.conj(u[j]) @ u[i])
        B[i, j] += J * S / 2 * (u[i] @ u[j]); B[j, i] += J * S / 2 * (u[i] @ u[j])
    A += h * np.eye(N)
    assert np.allclose(A.imag, 0) and np.allclose(B.imag, 0)
    A = A.real; B = B.real
    P, M = A + B, A - B          # H = 1/2 x P x + 1/2 p M p  (+const)

    def msqrt(X):
        w, V = np.linalg.eigh(X); return (V * np.sqrt(w)) @ V.T

    def minvsqrt(X):
        w, V = np.linalg.eigh(X); return (V / np.sqrt(w)) @ V.T
    Pi, Mi = minvsqrt(P), minvsqrt(M)
    Ps, Ms = msqrt(P), msqrt(M)
    xx = 0.5 * Pi @ msqrt(Ps @ M @ Ps) @ Pi
    pp = 0.5 * Mi @ msqrt(Ms @ P @ Ms) @ Mi
    nocc = 0.5 * (np.diag(xx) + np.diag(pp)) - 0.5
    return nocc.mean()


def ksum_delta(L, g, h, S=0.5, flip=False):
    k = 2 * np.pi * np.arange(L) / L
    KX, KY = np.meshgrid(k, k, indexing="ij")
    A, B = AB(KX, KY, g, h / (4 * S), flip)
    return 0.5 * (np.mean(A / np.sqrt(A * A - B * B)) - 1.0)


if __name__ == "__main__":
    print("m(g), E/N (S=1/2); delta via Duffy+GL n=160,320,640 and dblquad")
    for g in (0, .05, .1, .15, .2, .25, .3, .35, .4, .45, .48, .49, .495, .499):
        d = [delta(g, n) for n in (160, 320, 640)]
        dd = delta_dbl(g)
        print(f"g={g:<6} m={0.5 - d[2]:.10f}  E/N={energy(g, n=640):.8f}  "
              f"spread_GL={max(d) - min(d):.1e}  |GL-dbl|={abs(d[2] - dd):.1e}")
    for S in (0.5, 1.0, 1.5, 2.0):
        gc = brentq(lambda g: S - delta(g, 640), 0.3, 0.49999, xtol=1e-13)
        print(f"S={S}: g_c={gc:.10f}")
    k = (np.arange(400) + 0.5) * 2 * np.pi / 400 - np.pi
    KX, KY = np.meshgrid(k, k, indexing="ij")
    A, B = AB(KX, KY, 0.0)
    print("400x400 midpoint m(0) =", f"{0.5 - 0.5 * (np.mean(A / np.sqrt(A * A - B * B)) - 1):.7f}")
    print("real space vs k-sum (delta):")
    worst = 0
    for L in (4, 6, 8):
        for g in (0.0, 0.2, 0.35):
            for h in (0.05, 0.3):
                r = realspace_delta(L, g, h); q = ksum_delta(L, g, h)
                worst = max(worst, abs(r - q))
                print(f"  L={L} g={g} h={h}: real={r:.12f} ksum={q:.12f} diff={abs(r - q):.1e}")
    print("max |real - ksum| =", f"{worst:.1e}")
    print("negative controls (L=6, g=0.2, h=0.3):")
    print("  gamma2 sign flipped in formula: ksum=", f"{ksum_delta(6, .2, .3, flip=True):.6f}",
          " real=", f"{realspace_delta(6, .2, .3):.6f}")
    print("  duplicated NN bond in real space: real=", f"{realspace_delta(6, .2, .3, dup_bond=True):.6f}",
          " ksum=", f"{ksum_delta(6, .2, .3):.6f}")
