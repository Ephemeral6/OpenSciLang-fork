"""Primal-dual search. Any iterate yields prices. Its numerical accuracy is not a premise."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import time

import numpy as np
from numba import njit

from localstudy import counts, load
from limits import SCALE, build


@njit
def project(p, ends):
    # Euclidean projection onto consecutive unit simplexes.
    for j in range(len(ends)-1):
        l, h = ends[j], ends[j+1]
        if h-l == 1:
            p[l] = 1.
        elif h-l == 2:
            p[l] = min(1., max(0., (1.+p[l]-p[l+1])*.5))
            p[l+1] = 1.-p[l]
        else:
            s = -1.
            for a in range(l, h):
                s += p[a]
            prev, threshold = h-l, s/(h-l)
            while True:
                n = 0
                s = -1.
                for a in range(l, h):
                    if p[a] > threshold:
                        n += 1
                        s += p[a]
                if n >= prev or n == 0:
                    break
                prev, threshold = n, s/n
            for a in range(l, h):
                p[a] = max(0., p[a]-threshold)


@njit
def iterate(f, p, w, mean_p, mean_w, block, labels, a, b, rr, cc,
            tau, sigma, rho, rhs, steps):
    grad = np.empty_like(f)
    h = np.empty_like(p)
    g = np.empty_like(w)
    mean_p[:] = 0.
    mean_w[:] = 0.
    for it in range(steps):
        for j in range(len(f)):
            grad[j] = -p[a[j]]-p[b[j]]
        for j in range(len(rr)):
            grad[cc[j]] += w[rr[j]]
        # Extrapolate the primal after a blockwise projection.
        for j in range(len(f)):
            old = f[j]
            f[j] += tau[j]*grad[j]
            grad[j] = old
        project(f, block)
        h[:] = -rhs
        for j in range(len(f)):
            grad[j] = 2*f[j]-grad[j]
            h[a[j]] += grad[j]
            h[b[j]] += grad[j]
        g[:] = 0.
        for j in range(len(rr)):
            g[rr[j]] += grad[cc[j]]
        for j in range(len(w)):
            w[j] -= rho[j]*g[j]
        project(w, labels)
        for j in range(len(p)):
            p[j] += sigma[j]*h[j]
        mean_p += p
        mean_w += w
    mean_p /= steps
    mean_w /= steps


def integer_bound(p, w, rhs, meta):
    # Explicit feasibility, all costs and final rounding checked in integers.
    a, b, sites, n, rr, cc, groups, start = meta
    assert np.isfinite(p).all() and np.isfinite(w).all()
    assert np.max(np.abs(p)) < 1e4 and np.min(w, initial=0) >= -1e-5
    assert np.max(w, initial=0) < 2
    y = np.rint(p*SCALE).astype(np.int64)
    z = np.maximum(0, np.rint(w*SCALE).astype(np.int64))
    if len(z):
        z[groups] += np.maximum(0, SCALE-np.add.reduceat(z, groups))
        assert np.min(np.add.reduceat(z, groups)) >= SCALE and min(z) >= 0
    credit = np.zeros(len(a), dtype=np.int64)
    np.add.at(credit, cc, z[rr])
    q = np.full(n, -(1 << 55), dtype=np.int64)
    np.maximum.at(q, sites, credit-y[a]-y[b])
    assert np.all(q[sites]+y[a]+y[b] >= credit) and np.all(np.abs(q) < 1 << 42)
    num = sum(map(int, q)) + sum(int(s)*int(t) for s, t in zip(y, rhs[:start]))
    return num, y, z, q


def search(x, mode, epochs=5, steps=160, rate=1., edges=None, shape=None, match_cuts=True):
    kw = dict(shape=shape, match_cuts=match_cuts)
    if edges is not None:
        kw["edges"] = edges
    rhs, meta, k, _, _ = build(x, mode, **kw)
    a, b, sites, n, rr, cc, groups, start = meta
    block = np.r_[0, np.cumsum(np.bincount(sites))]
    labels = np.r_[groups, k]
    tau = .99*rate/np.maximum.reduceat(2+np.bincount(cc, minlength=len(a)), block[:-1])[sites]
    sigma = .99/rate/np.maximum(1, np.bincount(np.r_[a,b], minlength=start))
    rho = np.ones(k)
    if k:
        degree = np.maximum.reduceat(np.bincount(rr), groups)
        rho = np.repeat(.99/rate/degree, np.diff(labels))
    p = np.zeros(start)
    w = np.repeat(1./np.diff(labels), np.diff(labels))
    f = np.repeat(1./np.diff(block), np.diff(block))
    counts_rhs = rhs[:start].astype(float)
    mean_p, mean_w = p.copy(), w.copy()
    best = None
    trace = []
    for epoch in range(epochs):
        iterate(f, p, w, mean_p, mean_w, block, labels, a, b, rr, cc,
                tau, sigma, rho, counts_rhs, steps)
        for prices, weight in ((p, w), (mean_p, mean_w)):
            cert = integer_bound(prices, weight, rhs, meta)
            if best is None or cert[0] < best[0]:
                best = cert
        trace.append(best[0])
    return best, trace, (len(a), len(groups), k)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--rules", nargs="+", default=["S1B", "M1B"])
    p.add_argument("--epochs", type=int, default=5)
    p.add_argument("--steps", type=int, default=160)
    p.add_argument("--rate", type=float, default=1.)
    p.add_argument("--ids", type=int, nargs="+")
    a = p.parse_args()
    with a.out.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["language", "rule", "base", "observed", "lower", "numerator",
                         "decisions", "agreements", "inequalities"])
        for i, name, x in load(a.archive, a.ids or range(1, 111)):
            b, o = counts(x)
            for rule in a.rules:
                tm = time.perf_counter()
                best, trace, sizes = search(x, rule, a.epochs, a.steps, a.rate)
                low = len(x)*600-best[0]//SCALE
                assert low <= o
                writer.writerow([i, rule, b, o, low, best[0], *sizes])
                f.flush()
                print(i, rule, round(time.perf_counter()-tm, 2),
                      [len(x)*600-v//SCALE-b for v in trace], round((o-low)/(o-b), 4), flush=True)
