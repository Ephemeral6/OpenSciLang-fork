"""Sharp two-sided width bounds using nested sets of eligible partners."""
from pathlib import Path
import itertools
import sys

import numpy as np

from envelope import getbins, nu, write


def optimize(e, E, m, wide):
    """Optimize width between ranks m and n+1-m over all pairings.
    E has the two extremal columns (here stored as rows) of each ordered bin.
    For the narrow case, its closest point to 180 is chosen for every bin.
    """
    n = len(e)
    assert n >= 2*m
    if wide:
        zl, zr = E[0, :m], 360-E[1, -m:][::-1]
        chosen = e[:2*m]
        # Minimize t_l+t_r with both costs <= their thresholds.
        sign = 1.
    else:
        close = np.clip(180., E[0], E[1])
        center = close[m-1:n+1-m]
        zl, zr = center[center <= 180.][::-1], 360-center[center > 180.]
        chosen = e[2*(m-1):][::-1]
        # Maximize t_l+t_r with both costs >= their thresholds.
        sign = -1.
    assert len(zl)+len(zr) == len(chosen) and min(len(zl), len(zr)) > 0
    assert max(zl.max(), zr.max()) <= 180
    u, weights = np.unique(chosen, return_counts=True)
    if not wide:
        u, weights = u[::-1], weights[::-1]
    # Supply sorted from more to less useful. d[k] items need at least
    # the opportunities available at u[k]. These opportunities are nested.
    d = np.cumsum(weights[::-1])[::-1]

    def costs(z):
        v, count = np.unique(z, return_counts=True)
        if not wide:
            v, count = v[::-1], count[::-1]
        return sign*nu(u[:, None], v[None, :]), np.cumsum(count)

    left, nl = costs(zl)
    right, nr = costs(zr)
    assert np.all(np.diff(left, axis=1) >= 0) and np.all(np.diff(right, axis=1) >= 0)
    candidates = np.unique(left.ravel())
    limit = np.full(len(candidates), -np.inf)
    for k, target in enumerate(d):
        able = np.r_[0, nl][np.searchsorted(left[k], candidates, side="right")]
        need = target-able
        lower = np.r_[right[k], np.inf][np.searchsorted(nr, need)]
        limit = np.maximum(limit, np.where(need > 0, lower, -np.inf))
    i = np.argmin(candidates+limit)
    assert np.isfinite(limit[i])
    a, b = sign*candidates[i], sign*limit[i]
    # Build a simultaneous witness. Rank slots by the least useful e-index
    # that still fits. Assign in that order and verify on untruncated angles.
    def last(z, t):
        v, idx = np.unique(z, return_inverse=True)
        k = np.sum(sign*nu(u[:, None], v[None, :]) <= sign*t + 2e-12, axis=0)
        assert k.min() >= 1
        return np.cumsum(weights)[k[idx]-1]
    cap = np.r_[last(zl, a), last(zr, b)]
    order = np.argsort(cap, kind="stable")
    assert np.all(np.sort(cap) >= np.arange(1, len(cap)+1))
    partner = np.empty_like(chosen)
    partner[order] = chosen
    if wide:
        Y = np.r_[E[0, :m], E.mean(axis=0)[m:-m], E[1, -m:]]
        x = np.r_[partner[:m], e[2*m:], partner[m:][::-1]]
    else:
        Y = close
        s = len(zl)
        x = np.r_[e[:m-1], partner[:s][::-1], partner[s:], e[m-1:2*(m-1)]]
    assert np.array_equal(np.sort(x), e)
    y = np.sort(nu(x, Y))
    assert abs((y[n-m]-y[m-1])-(360-a-b)) < 1e-9
    return dict(m=m, extreme="widest" if wide else "narrowest", left=a,
                right=360-b, span=360-a-b, n_left=len(candidates),
                linear_q16=np.quantile(y, .16), linear_q84=np.quantile(y, .84),
                linear_width=np.quantile(y, .84)-np.quantile(y, .16))


def checks():
    rows = []
    rng = np.random.default_rng(825012)
    for j in range(12):
        e = np.round(np.sort(rng.uniform(0, .85, 6)), 1)
        z = np.r_[np.sort(rng.integers(50, 166, 3)), np.sort(rng.integers(194, 305, 3))]
        if j == 0:
            e[:] = .5
        # Vary bin widths. Choose alternatives for each side explicitly.
        Z = np.sort(np.array([z - rng.uniform(0, 5, 6), z + rng.uniform(0, 5, 6)]))
        for m, wide in itertools.product([1, 2, 3], [False, True]):
            o = optimize(e, Z, m, wide)
            Y = np.r_[Z[0, :3], Z[1, 3:]] if wide else np.r_[Z[1, :3], Z[0, 3:]]
            values = np.sort(nu(np.array(list(itertools.permutations(e))), Y), axis=1)
            width = values[:, 6-m]-values[:, m-1]
            best = np.max(width) if wide else np.min(width)
            assert abs(best-o["span"]) < 1e-10
            rows.append(dict(test=j, m=m, extreme=o["extreme"], brute=best, nested=o["span"]))
    return rows


def main(folder):
    write(folder/"joint_small.csv", checks())
    e, E = getbins(folder)
    rows = []
    for de, dE in [(0., 0.), (.0001, .02), (.001, .1), (.005, .5), (.01, 1.)]:
        Z = np.array([E[0]-dE, E[1]+dE])
        for m, wide in itertools.product([16000, 16001], [True, False]):
            x = e[0]-de if wide else e[1]+de
            q = dict(de=de, dE=dE, **optimize(x, Z, m, wide))
            rows.append(q)
            if de in (0, .005):
                print(q)
    write(folder/"joint.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
