"""Rigorous lower bound for the 3D Novaga-Song Gaussian-clock inequality.

B(sigma) = (sqrt2/sigma) * Int_{R^3} F(q(y)) dy,  q = 1_Ball * gamma_sigma, |Ball| = 1,
F(u) = u * Int_0^inf [1 - Phi(t)^(1/u) - Phi(-t)^(1/u)] dt   (Novaga-Song, arXiv:2611.34898v2, Sec. 2.1-2.2).

Usage:  python ns3d_cert.py scan            # float scan over sigma + controls
        python ns3d_cert.py cert NUM DEN [NODES N]  # ball-arithmetic certificate at sigma = NUM/DEN
"""
import sys, math, time, bisect
from multiprocessing import Pool

import numpy as np
from scipy import special, stats, integrate

R_BALL = (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0)
TMAX = 12.0


# ---------------------------------------------------------------- float part
def F_float(u, nt=6001):
    """F(u) by Simpson on [0, TMAX] (float, for scans and controls only)."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    t = np.linspace(0.0, TMAX, nt)
    a = 1.0 / u[:, None]
    h = 1.0 - np.exp(a * special.log_ndtr(t)[None, :]) - np.exp(a * special.log_ndtr(-t)[None, :])
    return u * integrate.simpson(h, x=t, axis=1)


def q_float(rho, s, r=R_BALL):
    rho = np.asarray(rho, dtype=float)
    a, b = (r - rho) / s, (r + rho) / s
    with np.errstate(divide="ignore", invalid="ignore"):
        out = special.ndtr(a) + special.ndtr(b) - 1.0 - (s / rho) * (stats.norm.pdf(a) - stats.norm.pdf(b))
    c = r / s
    return np.where(rho > 1e-9, out, 2 * special.ndtr(c) - 1 - 2 * c * stats.norm.pdf(c))


def table():
    s_nodes = np.linspace(-10.3, 7.5, 9001)
    u = special.ndtr(s_nodes)
    return u, F_float(u)


def B_float(s, U, FU, n=40001):
    rho = np.linspace(0.0, R_BALL + 10 * s, n)
    f = rho ** 2 * np.interp(q_float(rho, s), U, FU, left=0.0, right=0.0)
    return math.sqrt(2) / s * 4 * math.pi * integrate.simpson(f, x=rho)


def scan():
    U, FU = table()
    print("== controls ==")
    # (a) closed form of q against the noncentral chi-square cdf
    err = 0.0
    for s in (0.1, 0.22, 0.5):
        for rho in (0.01, 0.3, 0.62, 1.0, 2.0):
            ref = stats.ncx2.cdf((R_BALL / s) ** 2, 3, (rho / s) ** 2)
            err = max(err, abs(float(q_float(rho, s)) - ref))
    print(f"(a) max |q_closed - ncx2.cdf| over 15 points = {err:.2e}")
    # (b) two-cell case of Novaga-Song (7): sqrt2*J(u) >= F(u)+F(1-u), equality at u=1/2
    uu = np.linspace(0.01, 0.99, 99)
    J = stats.norm.pdf(special.ndtri(uu))
    gap = math.sqrt(2) * J - F_float(uu) - F_float(1 - uu)
    print(f"(b) min_u [sqrt2 J - F(u) - F(1-u)] = {gap.min():.3e} at u = {uu[gap.argmin()]:.2f};"
          f" value at u=1/2: {gap[49]:.2e}")
    # (c) flat limit: sqrt2 * Int F(Phi(s)) ds <= 1 (sigma -> 0 limit of B / (36 pi)^(1/3))
    ss = np.linspace(-12, 12, 24001)
    c0 = math.sqrt(2) * integrate.simpson(np.interp(special.ndtr(ss), U, FU), x=ss)
    print(f"(c) c0 = sqrt2*Int F(Phi(s))ds = {c0:.6f}; c0*(36pi)^(1/3) = {c0*(36*math.pi)**(1/3):.6f}")
    # (d) cube tiling: B_ball(sigma) <= B_cube(sigma) <= 6
    for s in (0.15, 0.22, 0.3):
        y = np.linspace(-0.5 - 8 * s, 0.5 + 8 * s, 241)
        p1 = special.ndtr((0.5 - y) / s) - special.ndtr((-0.5 - y) / s)
        P = p1[:, None, None] * p1[None, :, None] * p1[None, None, :]
        Fc = np.interp(P.ravel(), U, FU).reshape(P.shape)
        I = integrate.simpson(integrate.simpson(integrate.simpson(Fc, x=y), x=y), x=y)
        print(f"(d) sigma={s}: B_cube = {math.sqrt(2)/s*I:.5f}  B_ball = {B_float(s, U, FU):.5f}  (cube S = 6)")
    # (e) negative control: Gaussian isoperimetry applied to each cell separately
    #     (2 sigma A(y) >= sum J(p_i)) gives S >= (1/sigma) Int J(q), which stays below the sphere value
    for s in (0.02, 0.05, 0.1, 0.217, 0.3):
        rho = np.linspace(0.0, R_BALL + 10 * s, 40001)
        qq = np.clip(q_float(rho, s), 1e-300, 1 - 1e-16)
        Jq = stats.norm.pdf(special.ndtri(qq))
        print(f"(e) sigma={s}: (1/sigma) Int J(q) = {4*math.pi/s*integrate.simpson(rho**2*Jq, x=rho):.5f}"
              f"  vs sphere {(36*math.pi)**(1/3):.5f}")
    print("== scan of B_ball(sigma) ==")
    best = (0, 0)
    for s in np.arange(0.05, 0.401, 0.01):
        b = B_float(s, U, FU)
        best = max(best, (b, s))
        print(f"sigma={s:.3f}  B={b:.6f}")
    sf = np.arange(best[1] - 0.01, best[1] + 0.0101, 0.001)
    fine = [(B_float(s, U, FU), s) for s in sf]
    b, s = max(fine)
    print(f"best on 0.001 grid: sigma={s:.3f}  B={b:.7f}")


# ----------------------------------------------------------- rigorous part
def _flint():
    import flint
    flint.ctx.prec = 128
    return flint


def F_lower(u_flt):
    """Rigorous lower bound for F(u), u an exactly representable binary float.

    Int_0^inf h >= Int_0^TMAX h because h >= 0 on the reals; the latter is enclosed by
    acb.integral (arb's rigorous Gauss-Legendre/Petras integration of an analytic integrand)."""
    flint = _flint()
    acb, arb = flint.acb, flint.arb
    u = arb(u_flt)
    a = 1 / u
    s2 = arb(2).sqrt()

    def Phi(z):
        return (-z / s2).erfc() / 2

    def h(z, analytic):
        l1 = Phi(z).log(analytic=analytic)
        l2 = Phi(-z).log(analytic=analytic)
        return 1 - (a * l1).exp() - (a * l2).exp()

    val = acb.integral(h, 0, TMAX, rel_tol=arb(2) ** -60, eval_limit=10 ** 7)
    # endpoints are exact binary numbers; ship them as (mantissa, exponent) integers
    lo = (u * val.real).lower().man_exp()
    hi = (u * val.real).upper().man_exp()
    return u_flt, lo, hi


def _exact(me):
    import flint
    man, exp = me
    return flint.arb(man) * flint.arb(2) ** exp


def cert(num, den, n_nodes=9001, N=200000):
    flint = _flint()
    arb = flint.arb
    t0 = time.time()
    sigma = arb(num) / den
    r = (arb(3) / (4 * arb.pi())).root(3)
    # exact decimal nodes u_j in (0,1); F lower bounds at nodes
    s_nodes = np.linspace(-10.3, 7.5, n_nodes)
    us = sorted(set(float(x) for x in special.ndtr(s_nodes) if 0 < x < 1))
    with Pool(16) as pool:
        res = pool.map(F_lower, us, chunksize=20)
    U = [arb(x) for x, _, _ in res]
    FL = [_exact(lo) for _, lo, _ in res]
    Uf = [float(x) for x, _, _ in res]
    widths = max(float(_exact(hi) - _exact(lo)) for _, lo, hi in res)
    print(f"F table: {len(U)} nodes, max enclosure width {widths:.2e}, {time.time()-t0:.0f}s", flush=True)

    def chord_lower(x):
        """x exact arb (point). Lower bound for F(x) by chords of node lower bounds
        (F concave with F(0)=F(1)=0, so every chord lies below F)."""
        xf = float(x)
        j = bisect.bisect_right(Uf, xf)
        if j == 0:
            x0, f0, x1, f1 = arb(0), arb(0), U[0], FL[0]
        elif j == len(U):
            x0, f0, x1, f1 = U[-1], FL[-1], arb(1), arb(0)
        else:
            x0, f0, x1, f1 = U[j - 1], FL[j - 1], U[j], FL[j]
        if not (x0 <= x and x <= x1):
            raise RuntimeError("bracket")
        w = (x - x0) / (x1 - x0)
        return (f0 + w * (f1 - f0)).lower()

    s2 = arb(2).sqrt()
    inv_s2pi = 1 / (2 * arb.pi()).sqrt()

    def Phi(z):
        return (-z / s2).erfc() / 2

    def phi(z):
        return inv_s2pi * (-z * z / 2).exp()

    def q(rho):
        a, b = (r - rho) / sigma, (r + rho) / sigma
        return Phi(a) + Phi(b) - 1 - (sigma / rho) * (phi(a) - phi(b))

    R = 3  # q(3) < 1e-19 for sigma <= 0.25; dropping rho > R only lowers the bound (F >= 0)
    drho = arb(R) / N
    total = arb(0)
    qprev_hi = None
    for k in range(1, N + 1):
        rho = drho * k
        qk = q(rho)
        if k >= 2:
            # interval [rho_{k-1}, rho_k]: q decreasing, so q in [q(rho_k), q(rho_{k-1})]
            fl = min(chord_lower(arb(qk.lower())), chord_lower(arb(qprev_hi)))
            total += (drho * (k - 1)) ** 2 * drho * fl
        qprev_hi = qk.upper()
    Bl = s2 / sigma * 4 * arb.pi() * total
    print(f"sigma = {num}/{den}: rigorous B >= {Bl.lower()}  (enclosure of the lower Riemann sum: {Bl})")
    print(f"q(R) enclosure: {q(arb(R))}; elapsed {time.time()-t0:.0f}s")


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        scan()
    else:
        cert(*map(int, sys.argv[2:]))
