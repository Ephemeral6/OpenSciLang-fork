"""Independent check: Hu-Jin-Yan 2021 nominal feedback (tau sum 0, sigma 0) applied to shifted source.

Plant:   G_t = G_xx + sum_j tau_j G(eta_j,t), G_x(0)=0, G(1)=U
Control: U = sum_i k_i int_0^{xi_i} (xi_i - s) G(s) ds, k_i = 2 tau_i / S1(xi)
(products a_i(x) b_i(s) = 2 tau_i (xi_i - s)/S1 from Eq. (27) with beta=0; c = 0 suffices, derived by hand.)
"""
import mpmath as mp
import numpy as np

mp.mp.dps = 40
tau = [mp.mpf(10), mp.mpf(-10)]


def S1(pos):
    return 2 + sum(t * p**2 for t, p in zip(tau, pos))


def F(mu, xi, eta):
    """Characteristic function for real mu > 0 (lam = sqrt(mu))."""
    lam = mp.sqrt(mu)
    k = [2 * t / S1(xi) for t in tau]
    D = sum(t * mp.cosh(lam * e) for t, e in zip(tau, eta))
    rhs = sum(ki * ((mp.cosh(lam * x) - 1) / mu + D * x**2 / (2 * mu)) for ki, x in zip(k, xi))
    return mp.cosh(lam) + D / mu - rhs


def fd_spectrum(xi, eta, N=2000):
    """Finite-difference closed-loop matrix on nodes x_0..x_{N-1} (x_N = 1 eliminated by the control)."""
    h = 1.0 / N
    x = np.arange(N + 1) * h
    k = [2 * float(t) / float(S1(xi)) for t in tau]
    # control row: U = w . G  (trapezoid weights for int_0^{xi_i}(xi_i - s) G ds)
    w = np.zeros(N + 1)
    for ki, a in zip(k, xi):
        a = float(a)
        m = int(round(a / h))
        wt = np.full(m + 1, h); wt[0] = wt[-1] = h / 2
        w[: m + 1] += ki * wt * (a - x[: m + 1])
    # w[N] = 0 since xi_i < 1, so G_N = w[:N] . G[:N]
    A = np.zeros((N, N))
    for n in range(N):
        if n == 0:  # Neumann via ghost point G_{-1} = G_1
            A[0, 0] = -2 / h**2; A[0, 1] = 2 / h**2
        else:
            A[n, n - 1] += 1 / h**2; A[n, n] += -2 / h**2
            if n + 1 < N:
                A[n, n + 1] += 1 / h**2
            else:
                A[n, :] += w[:N] / h**2
    for t, e in zip(tau, eta):  # point evaluation by linear interpolation
        e = float(e); j = int(e // h); f = e / h - j
        A[:, j] += float(t) * (1 - f); A[:, j + 1] += float(t) * f
    ev = np.linalg.eigvals(A)
    return ev[np.argsort(-ev.real)][:4]


nom = [mp.mpf('0.6'), mp.mpf('0.8')]
true = [mp.mpf('0.6'), mp.mpf('0.74')]
print('S1 nominal =', mp.nstr(S1(nom), 15), ' S1 true =', mp.nstr(S1(true), 15))
k = [2 * t / S1(nom) for t in tau]
print('k_i =', [mp.nstr(v, 15) for v in k])
print('F(0+) limit ~ F(1e-12) =', mp.nstr(F(mp.mpf('1e-12'), nom, true), 10),
      ' S1t/S1n =', mp.nstr(S1(true) / S1(nom), 10))
grid = [mp.mpf(i) / 100 for i in range(1, 2001)]
vals = [F(m, nom, true) for m in grid]
roots = []
for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
    if fa * fb < 0:
        roots.append(mp.findroot(lambda m: F(m, nom, true), (a, b), solver='anderson'))
print('positive real roots mu in (0,20] (mismatch):', [mp.nstr(r, 15) for r in roots])
# negative control: matched positions -> no positive real root
vals0 = [F(m, nom, nom) for m in grid]
print('matched case sign changes in (0,20]:', sum(1 for a, b in zip(vals0, vals0[1:]) if a * b < 0),
      ' F(0+)=', mp.nstr(F(mp.mpf('1e-12'), nom, nom), 10))
for N in (1000, 2000, 4000):
    print('FD N=%d mismatch top eigenvalues:' % N, np.round(fd_spectrum(nom, true, N), 6))
print('FD N=4000 matched top eigenvalues:', np.round(fd_spectrum(nom, nom, 4000), 6),
      ' target -(pi/2)^2 =', round(-(np.pi / 2) ** 2, 6))

# ---- extra items (added after first pass) ----
def F_any(mu, xi, eta, gain=True):
    mu = mp.mpf(mu)
    lam = mp.sqrt(mu)  # complex for mu<0; F stays real
    k = [2 * t / S1(xi) for t in tau] if gain else [0, 0]
    D = sum(t * mp.cosh(lam * e) for t, e in zip(tau, eta))
    rhs = sum(ki * ((mp.cosh(lam * x) - 1) / mu + D * x**2 / (2 * mu)) for ki, x in zip(k, xi))
    return mp.re(mp.cosh(lam) + D / mu - rhs)


def top_real_root(f, lo, hi, n=4000):
    g = [lo + (hi - lo) * mp.mpf(i) / n for i in range(n + 1)]
    g = [m for m in g if m != 0]
    v = [f(m) for m in g]
    r = None
    for a, b, fa, fb in zip(g, g[1:], v, v[1:]):
        if fa * fb < 0:
            r = mp.findroot(f, (a, b), solver='anderson')
    return r


for b2 in [(0.6, 0.78), (0.65, 0.8), (0.6, 0.75), (0.6, 0.7)]:
    eta = [mp.mpf(str(b2[0])), mp.mpf(str(b2[1]))]
    r = top_real_root(lambda m: F_any(m, nom, eta), mp.mpf(-30), mp.mpf(20))
    print('eta=', b2, ' S1_true=', mp.nstr(S1(eta), 6), ' largest real root of F in (-30,20):', mp.nstr(r, 12),
          ' FD N=2000 top:', np.round(fd_spectrum(nom, eta, 2000)[:2], 5))
# open loop U=0, sources at nominal: eigenfunction cosh(lam x)+D/mu with phi(1)=0
r = top_real_root(lambda m: F_any(m, nom, nom, gain=False), mp.mpf(-30), mp.mpf(20))
print('open loop (U=0) largest real root:', mp.nstr(r, 12))
# paper Section 4: tau=(1,-1,3), S2 = sum tau_i cosh(sqrt(3) x_i); lower bound over (0,1)^3
l3 = mp.sqrt(3)
print('S2 nominal (0.3,0.4,0.5):', mp.nstr(mp.cosh(0.3*l3) - mp.cosh(0.4*l3) + 3*mp.cosh(0.5*l3), 12),
      ' inf over (0,1)^3 = 1 - cosh(sqrt3) + 3 =', mp.nstr(4 - mp.cosh(l3), 12))

# L2 trajectories as described in the record (N=200, implicit Euler dt=1e-3, u0 = 6 sin(pi x) + 1)
def fd_matrix_only(xi, eta, N):
    h = 1.0 / N; x = np.arange(N + 1) * h
    k = [2 * float(t) / float(S1(xi)) for t in tau]
    w = np.zeros(N + 1)
    for ki, a in zip(k, xi):
        a = float(a); m = int(round(a / h))
        wt = np.full(m + 1, h); wt[0] = wt[-1] = h / 2
        w[: m + 1] += ki * wt * (a - x[: m + 1])
    A = np.zeros((N, N)); A[0, 0] = -2 / h**2; A[0, 1] = 2 / h**2
    for n in range(1, N):
        A[n, n - 1] += 1 / h**2; A[n, n] += -2 / h**2
        if n + 1 < N: A[n, n + 1] += 1 / h**2
        else: A[n, :] += w[:N] / h**2
    for t, e in zip(tau, eta):
        e = float(e); j = int(e // h); f = e / h - j
        A[:, j] += float(t) * (1 - f); A[:, j + 1] += float(t) * f
    return A, x[:N]


for b2 in [(0.6, 0.8), (0.6, 0.78), (0.65, 0.8), (0.6, 0.75), (0.6, 0.74), (0.6, 0.7)]:
    eta = [mp.mpf(str(b2[0])), mp.mpf(str(b2[1]))]
    A, x = fd_matrix_only(nom, eta, 200); h = 1 / 200; dt = 1e-3
    u = 6 * np.sin(np.pi * x) + 1.0; Mi = np.linalg.inv(np.eye(200) - dt * A); out = [np.sqrt(h * u @ u)]
    for n in range(1, 4001):
        u = Mi @ u
        if n in (1000, 2000, 4000): out.append(np.sqrt(h * u @ u))
    print('L2 t=0,1,2,4 eta=', b2, ['%.4e' % v for v in out])
