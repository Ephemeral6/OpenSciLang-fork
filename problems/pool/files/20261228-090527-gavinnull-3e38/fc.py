"""Feldman-Cousins (PRD 57, 3873, 1998) Poisson interval with known background.

Neyman construction with likelihood-ratio ordering
R(n; mu) = P(n | mu + b) / P(n | mu_best + b), mu_best = max(0, n - b).
For each mu on a grid, add n in decreasing R until the summed probability
reaches CL; the interval for observed n0 is the set of mu whose acceptance
set contains n0.  Usage: python fc.py
"""
import numpy as np
from scipy.stats import poisson

NMAX = 200


def accept_set(mu, b, cl):
    n = np.arange(NMAX)
    p = poisson.pmf(n, mu + b)
    mubest = np.maximum(0.0, n - b)
    r = p / poisson.pmf(n, mubest + b)
    order = np.argsort(-r, kind="stable")
    csum = np.cumsum(p[order])
    k = np.searchsorted(csum, cl) + 1  # first index where csum >= cl
    return set(order[:k].tolist())


def fc_interval(n0, b, cl, step=1e-4, mumax=20.0):
    mus = np.arange(0.0, mumax, step)
    inside = np.array([n0 in accept_set(m, b, cl) for m in mus])
    if not inside.any():
        return None
    idx = np.nonzero(inside)[0]
    # report also whether the accepted region is contiguous
    contiguous = (idx[-1] - idx[0] + 1) == idx.size
    return mus[idx[0]], mus[idx[-1]], contiguous


if __name__ == "__main__":
    cases = [
        # controls against published FC values
        (0, 0.0, 0.90), (4, 0.0, 0.90), (4, 4.0, 0.90), (0, 0.0, 0.95),
        # claim
        (4, 0.0, 0.95), (4, 4.0, 0.95),
        # neighbouring cases for context
        (3, 0.0, 0.95), (5, 0.0, 0.95), (4, 3.0, 0.95), (4, 5.0, 0.95),
    ]
    for n0, b, cl in cases:
        lo, hi, contig = fc_interval(n0, b, cl, step=1e-3)
        print(f"n0={n0} b={b:.1f} CL={cl:.2f}: [{lo:.3f}, {hi:.3f}]"
              f" contiguous={contig}")
    # refine the two claimed cases with a finer grid near the edges
    for n0, b in [(4, 0.0), (4, 4.0)]:
        lo, hi, contig = fc_interval(n0, b, 0.95, step=1e-4, mumax=12.0)
        print(f"fine n0={n0} b={b:.1f} CL=0.95: [{lo:.4f}, {hi:.4f}]"
              f" contiguous={contig}")
