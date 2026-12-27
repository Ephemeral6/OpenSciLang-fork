"""Optional cycle strengthening of the three-chip relaxation.
The search uses a one-vs-rest projection graph (Sontag & Jaakkola, 2007).
Only the path parity and integer price inequalities are needed for verification.
"""
import argparse
import csv
import json
from fractions import Fraction
from math import lcm
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import dijkstra

from grid import survey, baseline
from triangles import triangulate
from price import model


def indices(h, starts):
    labels, tris, _ = triangulate(h)
    counts = {i: np.array([v[t] for t in labels[i]]) for i, v in enumerate(h)}
    table = {}
    for start, tri in zip(starts, tris):
        ids = np.arange(np.prod([len(labels[i]) for i in tri])).reshape(
            *(len(labels[i]) for i in tri)) + start
        for a, b, d in [(0, 1, 2), (1, 2, 0), (0, 2, 1)]:
            i, j = tri[a], tri[b]
            if i > j:
                i, j = j, i
                a, b = b, a
            table.setdefault((i, j), ids.transpose(a, b, d))
    return counts, table


def cycles(m, counts, table, solution, broad=False):
    # Signed nodes (chip, label index) and their complements.
    nodes = []
    indices = []
    for i, c in counts.items():
        size = 0 if len(c) == 1 else 1 if len(c) == 2 else len(c)
        indices.append(np.arange(len(nodes), len(nodes)+size))
        nodes.extend((i, q) for q in range(size))
    n = len(nodes)
    rows, cols, costs = [], [], []
    for (i, j), cube in table.items():
        if not len(indices[i]) or not len(indices[j]):
            continue
        pair = solution[cube].sum(axis=2)
        d = counts[i][:, None]+counts[j][None, :]-2*pair
        a, b = np.broadcast_arrays(indices[i][:, None], indices[j][None, :])
        vals = np.clip(d[:a.shape[0], :a.shape[1]].ravel(), 0, m)
        a, b = a.ravel(), b.ravel()
        rows.extend((a, a+n, a, a+n))
        cols.extend((b, b+n, b+n, b))
        costs.extend((vals, vals, m-vals, m-vals))
    graph = csr_matrix((np.concatenate(costs)+(0 if broad else 1e-8),
                        (np.concatenate(rows), np.concatenate(cols))),
                       shape=(2*n, 2*n))
    paths = {}
    # Any path to the complementary copy must change truth value at least once.
    for start in range(0, n, 160):
        src = np.arange(start, min(start+160, n))
        dist, prev = dijkstra(graph, directed=False, indices=src,
                              return_predecessors=True, limit=m-1e-6)
        for r, s in enumerate(src):
            if not np.isfinite(dist[r, n+s]):
                continue
            v = n+s
            seq = []
            while v != s or not seq:
                i, j = nodes[v % n]
                seq.append((i, j, int(v >= n)))
                v = int(prev[r, v])
                assert v >= 0 and len(seq) <= 2*n
            seq.append((*nodes[s], 0))
            # Keep the shortest subpath that already reaches a complement.
            seen = {}
            bounds = (0, len(seq)-1)
            for r0, (i, j, bit) in enumerate(seq):
                t = seen.get((i, j, 1-bit))
                if t is not None and r0-t < bounds[1]-bounds[0]:
                    bounds = t, r0
                seen[i, j, bit] = r0
            if not broad:
                seq = seq[bounds[0]:bounds[1]+1]
            key = tuple(sorted((min(a[:2], b[:2]), max(a[:2], b[:2]), a[2]^b[2])
                               for a, b in zip(seq, seq[1:])))
            paths[key] = tuple(seq)
    return list(paths.values()) if broad else sorted(paths.values(), key=lambda x: (len(x), x))[:32]


def matrix(table, paths, n):
    rows, cols = [], []
    for k, seq in enumerate(paths):
        for (i, a, x), (j, b, y) in zip(seq, seq[1:]):
            if i > j:
                i, j, a, b = j, i, b, a
            ids = table[i, j]
            match = np.zeros(ids.shape[:2], dtype=bool)
            match[a, :] = True
            match[:, b] = ~match[:, b]
            vec = ids[~match if x != y else match].ravel()
            cols.append(vec)
            rows.append(np.full(vec.size, k))
    c = np.concatenate(cols)
    return coo_matrix((np.ones(len(c)), (np.concatenate(rows), c)),
                      shape=(len(paths), n)).tocsr()


def improve(h, iterations=3, seconds=18, target=None, broad=False):
    m = sum(h[0].values())
    c, mat, rhs, starts = model(h)
    counts, table = indices(h, starts)
    paths = []
    extra = None
    best = None
    for turn in range(iterations+1):
        t = time.perf_counter()
        kwargs = {} if not paths else dict(A_ub=-extra, b_ub=np.full(len(paths), -m))
        res = linprog(c, A_eq=mat, b_eq=rhs, method="highs-ds",
                      options={"time_limit": seconds}, **kwargs)
        if not res.success:
            print(res.message, flush=True)
            break
        packed = np.r_[res.eqlin.marginals, -res.ineqlin.marginals]
        assert np.isfinite(packed).all() and np.max(np.abs(packed)) < 10000
        scale = 1
        for t0 in np.unique(np.round(packed, 9)):
            scale = lcm(scale, Fraction(float(t0)).limit_denominator(1000).denominator)
            if scale > 1000000:
                scale = 1000000
                break
        vec = np.rint(packed*scale).astype(np.int64)
        p, penalty = vec[:len(rhs)], vec[len(rhs):]
        assert min(penalty, default=0) >= 0
        slack = c*scale - mat.T@p
        if paths:
            slack -= extra.astype(np.int64).T@penalty
        cert = int(rhs@p) + m*int(penalty.sum()+np.minimum.reduceat(slack, starts).sum())
        lb = -(-cert//(2*scale))
        nonzero = [(int(w), seq) for w, seq in zip(penalty, paths) if w]
        print("step", turn, "LP gap", round(res.fun/2-baseline(h), 4), "integer lower",
              lb-baseline(h), "cuts", len(paths), len(nonzero), "time",
              round(time.perf_counter()-t, 2), flush=True)
        if best is None or best[0] < lb:
            best = (lb, scale, p, nonzero)
        if turn == iterations or (target is not None and lb >= target):
            break
        new = cycles(m, counts, table, res.x, broad)
        if not new:
            break
        paths.extend(new)
        extra = matrix(table, paths, len(c))
    return best


def main(a):
    from lower import check, parse
    from refine import runs
    a.output.mkdir(parents=True, exist_ok=True)
    with a.upper.open(encoding="utf-8") as f:
        scores = {int(t["language"]): int(t["upper"]) for t in csv.DictReader(f)}
    for i, _, _, m, h, _ in survey(a.archive, a.ids or range(1, 111)):
        prior = a.prices/f"{i:03d}.txt"
        dest = a.output/f"{i:03d}.json"
        if i not in scores or not prior.exists() or dest.exists():
            continue
        (idx, scale, prices), = parse(prior.read_text(encoding="ascii"))
        assert i == idx
        low = check(h, scale, prices)[0]
        upper = min([scores[i]]+[u for u, *_ in runs(a.longer, i)])
        if upper <= low:
            continue
        print(i, "remaining", upper-low, flush=True)
        res = improve(h, a.iterations, a.seconds, upper, a.broad)
        if res is None:
            continue
        score, scale, prices, cuts = res
        assert score <= upper
        data = dict(language=i, lower=score, scale=scale, prices=prices.tolist(), paths=cuts)
        with dest.open("x", encoding="ascii") as f:
            json.dump(data, f, separators=(",", ":"))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    for name in "archive upper prices longer output".split():
        cli.add_argument(name, type=Path)
    cli.add_argument("--iterations", type=int, default=4)
    cli.add_argument("--seconds", type=int, default=60)
    cli.add_argument("--broad", action="store_true")
    cli.add_argument("--ids", nargs="+", type=int)
    main(cli.parse_args())
