"""Projection-only Newtonian tail T(x)=P(u>x), u = v_perp/sqrt(GM/s).

Model: e = EMAX*sqrt(U) (thermal truncated at EMAX), uniform mean anomaly,
isotropic line of sight, scale-free p(a) ~ 1/a at fixed s (=> u depends only
on orbit geometry, no extra weight).  Units a = GM = 1.

For a phase (e, E): r = 1 - e cos E, v^2 = 2/r - 1, and with n the line of
sight, u^2 = (2 - r) sqrt(1-(n.r)^2) (1-(n.v)^2).  Write n with polar angle
Theta from the orbit normal and azimuth Phi; S = sin^2 Theta, z = |cos Theta|.
For fixed Phi the condition u > x is (1-S a)(1-S b)^2 > c^2 with
a = cos^2(Phi-phi_r), b = cos^2(Phi-phi_v), c = x^2/(2-r); the left side
decreases in S, so the fraction of z in [0,1] satisfying it is 1 - z*, z* the
root in z (z=0 <=> S=1).  The remaining 3D integral over (e, E, Phi) uses
randomized (scrambled Sobol) quasi-Monte Carlo; the spread over independent
scrambles gives the numerical standard error.
"""
import sys
import numpy as np
from scipy.stats import qmc


def frac_z(a, b, c2, iters=48):
    # g(z) = (1 - a(1-z^2)) (1 - b(1-z^2))^2 - c2, increasing on [0, 1]
    S0 = 1.0
    g1 = (1 - a * S0) * (1 - b * S0) ** 2 - c2       # value at z = 0
    lo = np.zeros_like(a)
    hi = np.ones_like(a)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        S = 1 - mid * mid
        g = (1 - a * S) * (1 - b * S) ** 2 - c2
        neg = g < 0
        lo = np.where(neg, mid, lo)
        hi = np.where(neg, hi, mid)
    z = 0.5 * (lo + hi)
    return np.where(g1 >= 0, 1.0, 1.0 - z)


def tail_one(x, emax, m, seed, chunk=1 << 20):
    """One scrambled-Sobol estimate of P(u > x) with 2^m points."""
    x2 = x * x
    rmax = 2.0 - x2                    # need r < 2 - x^2 for c < 1
    elo = max(0.0, 1.0 - rmax)         # need e > 1 - rmax  (r_min = 1 - e)
    if elo >= emax:
        return 0.0
    eng = qmc.Sobol(d=3, scramble=True, seed=seed)
    total = 0.0
    n = 1 << m
    done = 0
    while done < n:
        k = min(chunk, n - done)
        U = eng.random(k)
        done += k
        e = elo + (emax - elo) * U[:, 0]
        ce = (1.0 - rmax) / e          # cos E > ce
        Emx = np.arccos(np.clip(ce, -1.0, 1.0))
        E = Emx * U[:, 1]
        Phi = np.pi * U[:, 2]
        cE, sE = np.cos(E), np.sin(E)
        r = 1 - e * cE
        q = np.sqrt(1 - e * e)
        phr = np.arctan2(q * sE, cE - e)
        phv = np.arctan2(q * cE, -sE)
        a = np.cos(Phi - phr) ** 2
        b = np.cos(Phi - phv) ** 2
        c = x2 / (2 - r)
        f = frac_z(a, b, c * c)
        # densities: e ~ 2e/emax^2, E in [0,pi] ~ (1 - e cosE)/pi, Phi ~ 1/pi on [0,pi)
        w = (emax - elo) * (2 * e / emax ** 2) * Emx * (r / np.pi)
        total += np.sum(w * f)
    return total / n


def tail(x, emax=0.999, m=22, nscr=16, seed0=0, pool=None):
    args = [(x, emax, m, seed0 + i) for i in range(nscr)]
    if pool is None:
        vals = [tail_one(*a) for a in args]
    else:
        vals = pool.starmap(tail_one, args)
    vals = np.array(vals)
    return vals.mean(), vals.std(ddof=1) / np.sqrt(nscr)


if __name__ == "__main__":
    from multiprocessing import Pool
    x = float(sys.argv[1])
    emax = float(sys.argv[2])
    m = int(sys.argv[3])
    nscr = int(sys.argv[4])
    with Pool(16) as pool:
        mu, se = tail(x, emax, m, nscr, 1000, pool)
    print(f"x={x} emax={emax} m={m} nscr={nscr} P={mu:.10e} se={se:.2e}")
