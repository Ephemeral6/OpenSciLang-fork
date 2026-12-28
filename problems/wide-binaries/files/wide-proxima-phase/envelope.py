"""Extremal ranks and finite cuts for binned e, E, with arbitrary pairing."""
from pathlib import Path
import csv
import itertools
import sys

import numpy as np


def nu(e, E_deg):
    half = np.deg2rad(E_deg) / 2
    return np.rad2deg(2 * np.arctan2(np.sqrt(1+e) * np.sin(half),
                                    np.sqrt(1-e) * np.cos(half)))


def write(path, rows):
    with path.open("w", newline="") as f:
        a = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        a.writeheader()
        a.writerows(rows)


def getbins(folder):
    with (folder/"bins.csv").open() as f:
        rows = list(csv.DictReader(f))
    def get(s):
        l, h, n = np.array([[float(v[k]) for k in ("lo", "hi", "count")]
                            for v in rows if v["axis"] == s]).T
        assert np.all(n == np.rint(n)) and sum(n) == 100000 and np.all(n >= 0)
        assert np.all(l < h) and np.all(l[1:] == h[:-1])
        return np.repeat(np.stack((l, h)), n.astype(int), axis=1)
    return get("e"), get("E_deg")


def ranks(e, z, m):
    """Smallest and largest possible m-th order statistics, clipped at 180.
    1-based m. Each input is a sorted 1D array of fixed values.
    """
    def f(a, b):
        return np.minimum(180., nu(a, b))
    lower = f(e[:m], z[:m][::-1])
    upper = f(e[m-1:], z[m-1:][::-1])
    return np.max(lower), np.min(upper)


def cut(e, z, t):
    """Minimum union upper bound and maximum matching cardinality."""
    assert 0 < t < 180
    u, v = np.unique(e), np.unique(z)
    c = np.searchsorted(e, u)
    # Loop over distinct thresholds, computing f directly on distinct angles.
    weights = np.cumsum(np.unique(z, return_counts=True)[1])
    b = np.r_[0, weights][(nu(u[:, None], v[None, :]) <= t).sum(axis=1)]
    j = np.argmin(c+b)
    # Independent: try largest e first. Consume the smallest eligible angle.
    # If no angle is eligible at this e, leave e unmatched.
    p = 0
    values, counts = np.unique(e, return_counts=True)
    for l, n in zip(values[::-1], counts[::-1]):
        candidate = np.searchsorted(nu(l, v), t, side="right")
        available = weights[candidate-1] if candidate else 0
        p += min(n, max(0, available-p))
    bound = min(len(z), c[j]+b[j])
    assert p == bound
    return dict(cut_e=u[j], below_e=c[j], eligible_E=b[j], maximum_count=bound)


def exhaustive():
    rng = np.random.default_rng(268114)
    tests = []
    for j in range(12):
        e = np.round(np.sort(rng.uniform(0., .9, 6)), 1)
        z = np.sort(rng.integers(60, 292, size=6))
        if j == 0:
            z[:] = [90, 120, 150, 180, 180, 240]
            e[:] = [0, 0, .25, .25, .5, .5]
        if j == 1:
            z[:] = [180, 181, 212, 230, 268, 270]
        if j == 2:
            z[:] = [105, 105, 105, 105, 105, 105]
        v = np.minimum(180., nu(e[None, :], np.array(list(itertools.permutations(z)))))
        v.sort(axis=1)
        a, b = np.array([ranks(e, z, m) for m in range(1, 7)]).T
        diff = np.max(np.abs([a-v.min(axis=0), b-v.max(axis=0)]))
        assert diff < 1e-10
        for t in (50., 115., 162.3, 172.2, 179.999):
            best = max((v <= t).sum(axis=1))
            pred = cut(e, z, t)["maximum_count"]
            assert best == pred
            tests.append(dict(test=j, permutations=len(v), max_rank_error=diff,
                              threshold=t, max_enumerated=best, max_cut=pred))
    return tests


def main(folder):
    write(folder/"small.csv", exhaustive())
    e, E = getbins(folder)
    rows, checks = [], []
    for de, dE in [(0., 0.), (.0001, .02), (.001, .1), (.005, .5), (.01, 1.)]:
        for side in ("low", "high"):
            mirror = side == "high"
            Z = 360-E[::-1, ::-1] if mirror else E
            l, h = e[0]-de, e[1]+de
            s, t = Z[0]-dE, Z[1]+dE
            assert l.min() >= 0 and h.max() < 1 and s.min() > 0 and t.max() < 360
            for m in [16000, 16001]:
                mn = ranks(l, s, m)[0]
                mx = ranks(h, t, m)[1]
                assert mn <= mx < 180
                qlo, qhi = (360-mx, 360-mn) if mirror else (mn, mx)
                rows.append(dict(de=de, dE=dE, side=side, rank_from_tail=m,
                                 min_deg=qlo, max_deg=qhi))
            for target in ([188., 187.8, 187.] if mirror else [162.1, 162.3, 165.]):
                threshold = 360-target if mirror else target
                checks.append(dict(de=de, dE=dE, side=side, target=target,
                                   **cut(l, s, threshold)))
    write(folder/"ranks.csv", rows)
    write(folder/"cuts.csv", checks)
    rng = np.random.default_rng(65125)
    example = []
    for name, y in [("same", e.mean(axis=0)), ("reversed", e.mean(axis=0)[::-1]),
                    ("permuted", rng.permutation(e.mean(axis=0)))]:
        q = np.quantile(nu(y, E.mean(axis=0)), [.16, .50, .84])
        example.append(dict(pairing=name, q16=q[0], q50=q[1], q84=q[2], width=q[2]-q[0]))
    write(folder/"examples.csv", example)
    print(*[v for v in rows+checks if v["de"] == .005], *example, sep="\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
