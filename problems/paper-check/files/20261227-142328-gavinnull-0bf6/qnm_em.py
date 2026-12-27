"""Electromagnetic QNMs of 4D Schwarzschild-AdS (R=1), Dirichlet psi->0 at infinity.

Ingoing EF: psi = exp(-i w r*) phi(r), x = 1/r. The radial equation becomes
    (P(x) phi')' + 2 i w phi' - l(l+1) phi = 0,   P(x) = 1 + x^2 - r0 x^3,
with r0 = r+ (1 + r+^2). Ingoing at the horizon = regular at x+ = 1/r+;
boundary condition phi(0) = 0.

Method A: Horowitz-Hubeny power series about x+, root of sum a_n (-x+)^n (mpmath).
Method B: Chebyshev collocation in z = x/x+, phi(0)=0 imposed by removing the z=0 node,
generalized eigenproblem (numpy).
Usage: python -I qnm_em.py
"""
import mpmath as mp
import numpy as np
from scipy.linalg import eig

mp.mp.dps = 40


def hh_sum(w, rp, l, N):
    rp = mp.mpf(rp)
    xp = 1 / rp
    r0 = rp * (1 + rp**2)
    # P(x) about y = x - xp: coefficients P_k
    P = [1 + xp**2 - r0 * xp**3, 2 * xp - 3 * r0 * xp**2, 1 - 3 * r0 * xp, -r0]
    dP = [P[1], 2 * P[2], 3 * P[3]]  # P'(x) in y
    Q1 = [dP[0] + 2j * w, dP[1], dP[2]]  # coefficient of phi'
    L = l * (l + 1)
    a = [mp.mpc(1)]
    for n in range(0, N):
        # coefficient of y^n: sum_k P_k m(m-1) a_m (m=n-k+2) + Q1_k m a_m (m=n-k+1) - L a_n = 0
        s = -L * a[n]
        for k in range(2, 4):
            m = n - k + 2
            if 0 <= m <= n:
                s += P[k] * m * (m - 1) * a[m]
        for k in range(1, 3):
            m = n - k + 1
            if 0 <= m <= n:
                s += Q1[k] * m * a[m]
        # k=1 of P term and k=0 of Q1 term contain a_{n+1}
        m = n + 1
        coef = P[1] * m * (m - 1) + Q1[0] * m
        a.append(-s / coef)
    y = -xp
    tot = mp.mpc(0)
    yp = mp.mpf(1)
    for an in a:
        tot += an * yp
        yp *= y
    return tot


def hh_root(guess, rp, l, N):
    # The recurrence denominator (n+1)(P_1 (n+1) + 2 i w) makes the sum singular at
    # w = -i (n+1) (3 r+ + 1/r+)/2 = -150.005i (n+1) for r+=100, right next to the
    # pure-imaginary QNMs; multiply out the first 6 such poles. The sum is not
    # normalised, so convergence is judged by stability of the root as N grows.
    rpm = mp.mpf(rp)
    P1 = -(3 * rpm + 1 / rpm)

    def F(w):
        fac = mp.mpc(1)
        for k in range(1, 7):
            fac *= (k * P1 + 2j * w) / rpm
        return hh_sum(w, rp, l, N) * fac
    return mp.findroot(F, mp.mpc(guess), verify=False, maxsteps=200)


def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    return D, x


def spectral(rp, l, N):
    D, t = cheb(N)
    z = (t + 1) / 2  # z in [0,1]
    D = 2 * D
    xp = 1.0 / rp
    r0 = rp * (1 + rp**2)
    x = xp * z
    P = 1 + x**2 - r0 * x**3
    dP = 2 * x - 3 * r0 * x**2
    # d/dx = (1/xp) d/dz ; unknowns phi at the nodes
    Dz = D / xp
    A = np.diag(P) @ Dz @ Dz + np.diag(dP) @ Dz - l * (l + 1) * np.eye(N + 1)
    B = -2j * Dz
    # phi(0)=0: drop the unknown and the equation at the last node (z=0).
    # The ODE is collocated at the remaining nodes; at z=1 (P=0) it acts as the
    # regularity (ingoing) condition.
    A, B = A[:-1, :-1], B[:-1, :-1]
    w, _ = eig(A, B)
    w = w[np.isfinite(w)]
    return w


if __name__ == "__main__":
    print("mpmath", mp.__version__, "numpy", np.__version__)
    rp, l = 100, 1
    print("Method B (Chebyshev), r+=100, l=1: modes with |w|<900, Im<0")
    for N in (60, 100, 140):
        w = spectral(rp, l, N)
        sel = sorted([v for v in w if abs(v) < 900 and v.imag < 0], key=lambda v: -v.imag)
        print(" N=%d:" % N, " ".join("%.10f%+.10fi" % (v.real, v.imag) for v in sel[:2]),
              "| others:", " ".join("%.5f%+.5fi" % (v.real, v.imag) for v in sel[2:]))
    print("Method A (HH series), r+=100, l=1")
    # one guess on each side of every mode; spurious zeros from the multiplied-out
    # factor would sit exactly at 150.005 k
    guesses = [-145j, -155j, -290j, -310j, -440j, -460j, -590j, -598j, 20 - 790j, 25 - 805j]
    for g in guesses:
        out = []
        for N in (200, 400, 800):
            out.append(hh_root(g, rp, l, N))
        print(" guess %s:" % g, " | ".join(mp.nstr(v, 12) for v in out))
    print("Control: r+=1000, l=1, n=0 (CKL Table 4 lists -1500.004789i)")
    for g in (-1490j, -1510j):
        print(" guess %s:" % g, " | ".join(mp.nstr(hh_root(g, 1000, l, N), 12) for N in (400, 800)))
    print("Extra: r+=50, l=1 (Musiri Table 1 numerical column, quoted from Daghigh et al. 2023)")
    for g in (-70j, -80j, -145j, -155j, -220j, -235j, -285j, -295j):
        print(" guess %s:" % g, " | ".join(mp.nstr(hh_root(g, 50, l, N), 12) for N in (200, 400)))
    print("Musiri eq.(24) analytic n=0: (3 r+^2 + 1)/(2 r+) =", (3 * 100**2 + 1) / 200)
