"""Find candidate dual certificates. The standalone audit does not need this solver."""
import argparse
from fractions import Fraction
from math import lcm
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from grid import baseline, survey
from triangles import triangulate


def model(h):
    terms, tris, occ = triangulate(h)
    sizes = [len(x) for x in terms]
    rows, cols, vals, rhs, edge, starts, costs = [], [], [], [], {}, [], []

    def append(ri, ci, sign):
        rows.append(np.asarray(ri, dtype=np.int32))
        cols.append(np.asarray(ci, dtype=np.int32))
        vals.append(np.full(len(ci), sign, dtype=np.int8))

    offset = 0
    for a, b, c in tris:
        starts.append(offset)
        shape = (sizes[a], sizes[b], sizes[c])
        ids = np.arange(np.prod(shape), dtype=np.int32).reshape(shape) + offset
        offset += ids.size
        for axis, p in enumerate((a, b, c)):
            z = ids.swapaxes(0, axis)
            append(np.repeat(np.arange(sizes[p])+len(rhs), z.size//sizes[p]), z.ravel(), 1)
            rhs.extend(h[p][x] for x in terms[p])
        # Share two-chip tables across each internal edge. The first row and
        # column are redundant given the one-chip histograms on each side.
        for u, v, axis in [(a, b, 2), (b, c, 0), (a, c, 1)]:
            z = np.moveaxis(ids, axis, 2)
            if u > v:
                u, v = v, u
                z = z.swapaxes(0, 1)
            count = (sizes[u]-1)*(sizes[v]-1)
            if not count or occ[u, v] == 1:
                continue
            if (u, v) not in edge:
                edge[u, v] = len(rhs)
                rhs.extend([0]*count)
                sign = 1
            else:
                sign = -1
            z = z[1:, 1:, :]
            append(np.repeat(np.arange(count)+edge[u, v], z.shape[2]), z.ravel(), sign)
        ab = 2//occ[tuple(sorted((a, b)))]
        bc = 2//occ[tuple(sorted((b, c)))]
        x, y, z = (np.array(terms[p]) for p in (a, b, c))
        costs.append((ab*(x[:, None, None] != y[None, :, None]) +
                      bc*(y[None, :, None] != z[None, None, :])).ravel())
    mat = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                     shape=(len(rhs), offset)).tocsc()
    return np.concatenate(costs).astype(np.int64), mat, np.array(rhs, dtype=np.int64), starts


def prices(h, seconds):
    c, mat, rhs, starts = model(h)
    res = linprog(c, A_eq=mat, b_eq=rhs, method="highs-ds", options={"time_limit": seconds})
    if not res.success:
        raise RuntimeError(res.message)
    y = res.eqlin.marginals
    scale = 1
    for t in np.unique(np.round(y, 9)):
        scale = lcm(scale, Fraction(float(t)).limit_denominator(1000).denominator)
        if scale > 1000000:
            scale = 1000000
            break
    assert np.isfinite(y).all() and np.max(np.abs(y)) < 10000
    p = np.rint(y*scale).astype(np.int64)
    slack = np.minimum.reduceat(c*scale - mat.T@p, starts)
    # For a genuine chart, the column counts in each triangle sum to m.
    # Add its minimum residual m times, even if rounding made this negative.
    m = sum(h[0].values())
    cert = int(rhs@p) + m*int(slack.sum())
    lower = -(-cert//(2*scale))
    return scale, p, lower, float(res.fun/2), len(c)


def generate(args):
    args.directory.mkdir(parents=True, exist_ok=True)
    group = args.ids or list(range(1, 111))
    for i, _, _, m, h, observed in survey(args.archive, group, args.relaxed):
        out = args.directory/f"{i:03d}.txt"
        if m < args.minimum or out.exists():
            continue
        t = time.perf_counter()
        try:
            scale, p, lower, opt, size = prices(h, args.seconds)
        except RuntimeError as error:
            print(i, str(error), flush=True)
            continue
        assert lower <= observed
        with out.open("x", encoding="ascii", newline="") as f:
            f.write(f"{i} {len(p)} {scale}\n")
            for j in range(0, len(p), 64):
                f.write(" ".join(map(str, p[j:j+64]))+"\n")
        b = baseline(h)
        print(i, size, round(time.perf_counter()-t, 2), lower-b, round(opt-b, 5), scale, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--ids", type=int, nargs="+")
    p.add_argument("--seconds", type=int, default=150)
    p.add_argument("--minimum", type=int, default=10)
    p.add_argument("--relaxed", action="store_true")
    generate(p.parse_args())
