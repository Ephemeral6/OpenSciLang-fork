"""Additional agreement inequalities involving subsets of neighbors."""
import argparse
import csv
from pathlib import Path
import time

import numpy as np
from numba import njit

from limits import build, SCALE
from dual import project
from localstudy import counts, load


@njit
def step(f, p, w, z, avg_p, avg_w, block, a, b, rr, cc, ar, ac,
         tau, sigma, rho, beta, need, nsteps):
    grad = np.empty_like(f)
    gap = np.empty_like(z)
    h = np.empty_like(p)
    g = np.empty_like(w)
    avg_p[:] = 0.
    avg_w[:] = 0.
    for _ in range(nsteps):
        for j in range(len(f)):
            grad[j] = -p[a[j]]-p[b[j]]
        for j in range(len(rr)):
            grad[cc[j]] += w[rr[j]]
        gap[:] = 1.
        for j in range(len(ar)):
            gap[ac[j]] -= w[ar[j]]
        for j in range(len(f)):
            old = f[j]
            f[j] += tau[j]*grad[j]
            grad[j] = old
        project(f, block)
        for j in range(len(z)):
            old = z[j]
            z[j] = min(2., max(0., z[j]+beta[j]*gap[j]))
            gap[j] = 2*z[j]-old
        h[:] = -need
        for j in range(len(f)):
            grad[j] = 2*f[j]-grad[j]
            h[a[j]] += grad[j]
            h[b[j]] += grad[j]
        g[:] = 0.
        for j in range(len(rr)):
            g[rr[j]] -= grad[cc[j]]
        for j in range(len(ar)):
            g[ar[j]] += gap[ac[j]]
        for j in range(len(w)):
            w[j] = max(0., w[j]+rho[j]*g[j])
        for j in range(len(p)):
            p[j] += sigma[j]*h[j]
        avg_p += p
        avg_w += w
    avg_p /= nsteps
    avg_w /= nsteps


def certify(p, w, rhs, meta, ar, ac):
    a, b, sites, n, rr, cc, first, start = meta
    assert np.isfinite(p).all() and np.isfinite(w).all()
    assert np.max(np.abs(p)) < 10000 and np.max(np.abs(w), initial=0) < 100
    y = np.rint(p*SCALE).astype(np.int64)
    z = np.maximum(0, np.rint(w*SCALE).astype(np.int64))
    charges = np.zeros(len(first), dtype=np.int64)
    np.add.at(charges, ac, z[ar])
    z[first] += np.maximum(0, SCALE-charges)
    charges[:] = 0
    np.add.at(charges, ac, z[ar])
    assert np.all(charges >= SCALE) and np.all(z >= 0)
    credit = np.zeros(len(a), dtype=np.int64)
    np.add.at(credit, cc, z[rr])
    q = np.full(n, -(1 << 55), dtype=np.int64)
    np.maximum.at(q, sites, credit-y[a]-y[b])
    assert np.all(q[sites]+y[a]+y[b] >= credit) and np.all(np.abs(q) < 1 << 42)
    num = sum(map(int, q)) + sum(int(r)*int(t) for r, t in zip(y, rhs[:start]))
    return num, y, z, q


def strengthen(x, rule="M1B", epochs=5, steps=320, rate=1., **opts):
    rhs, meta, k, ar, ac = build(x, rule, stars=True, **opts)
    a, b, sites, n, rr, cc, segs, start = meta
    block = np.r_[0, np.cumsum(np.bincount(sites))]
    tau = .99*rate/np.maximum.reduceat(2+np.bincount(cc, minlength=len(a)), block[:-1])[sites]
    sigma = .99/rate / np.maximum(1, np.bincount(np.r_[a,b], minlength=start))
    rho = .99/rate / np.bincount(np.r_[ar,rr], minlength=k)
    beta = .99*rate / np.bincount(ac, minlength=len(segs))
    p = np.zeros(start)
    w = np.zeros(k)
    z = np.zeros(len(segs))
    f = np.repeat(1./np.diff(block), np.diff(block))
    need = rhs[:start].astype(float)
    avg_p, avg_w = p.copy(), w.copy()
    best = None
    trace = []
    for epoch in range(epochs):
        step(f, p, w, z, avg_p, avg_w, block, a, b, rr, cc, ar, ac,
             tau, sigma, rho, beta, need, steps)
        for prices, weight in ((p, w), (avg_p, avg_w)):
            cert = certify(prices, weight, rhs, meta, ar, ac)
            if best is None or cert[0] < best[0]:
                best = cert
        trace.append(best[0])
    return best, trace, (len(a), len(segs), k)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--epochs", type=int, default=5)
    p.add_argument("--steps", type=int, default=320)
    p.add_argument("--rate", type=float, default=1.)
    p.add_argument("--ids", type=int, nargs="+")
    a = p.parse_args()
    with a.out.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["language", "rule", "base", "observed", "lower", "numerator",
                         "decisions", "agreements", "inequalities"])
        for i, name, x in load(a.archive, a.ids or range(1, 111)):
            b, o = counts(x)
            tm = time.perf_counter()
            best, trace, sizes = strengthen(x, "M1B", a.epochs, a.steps, a.rate)
            low = len(x)*600-best[0]//SCALE
            assert low <= o
            writer.writerow([i, "M1B", b, o, low, best[0], *sizes])
            f.flush()
            print(i, round(time.perf_counter()-tm, 2),
                  [len(x)*600-v//SCALE-b for v in trace], round((o-low)/(o-b), 4), flush=True)
