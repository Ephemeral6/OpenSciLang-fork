"""Independent numeric check from the ZIP, without importing the analysis.
Usage: python crosscheck.py WCS-Data-20110316.zip edges.csv errors.csv
Requires numpy, pandas and scipy. Produce edges.csv with wcs.py --edges.
"""
import csv
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment


def join(path):
    digest = "6708e7edf8ee7fa65977b545bc8cb28b0918e8ab235d21527f140e4d95aae19a"
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("unexpected archive")
    with ZipFile(path) as z:
        def load(file, columns, skip=0):
            with z.open("WCS-Data-20110316/" + file + ".txt") as f:
                return pd.read_csv(f, sep="\t", names=columns.split(), skiprows=skip,
                                   quoting=csv.QUOTE_NONE, keep_default_na=False)
        data = load("term", "lang who chip code")
        grid = load("chip", "chip row col coord")
        names = load("dict", "lang num name code", 1)
    assert len(data) == 863280 and not data.duplicated(["lang", "who", "chip"]).any()
    names = names.drop(columns="num").drop_duplicates()
    codes = names.drop_duplicates(["lang", "code"], keep=False)
    codes = codes[~codes.name.isin(["blank", "??", "unknown", "unclear"]) &
                  ~codes.code.isin(["", "??"])]
    df = data.merge(codes, on=["lang", "code"], validate="m:1").merge(
        grid[grid.col > 0], on="chip", validate="m:1")
    assert len(df) == 793108
    df["label"] = pd.factorize(df.code)[0]
    # Reindex the right column by its predecessor, then join on respondent.
    left = df[["lang", "who", "row", "col", "label"]]
    right = left.assign(col=(left.col - 2) % 40 + 1)
    joined = left.merge(right, on=["lang", "who", "row", "col"], validate="1:1")
    by_chip = {k: t.label.to_numpy() for k, t in left.groupby(["lang", "row", "col"])}
    return joined, by_chip


@lru_cache(None)
def distribution(hist, m):
    """Number of labelled m-matchings with each possible agreement count.
    Count matchings with j distinguished agreements, then recover exact counts.
    """
    A, B = sum(x for x, y in hist), sum(y for x, y in hist)
    coeff = [1]
    for x, y in hist:
        factor = [comb(x, j)*comb(y, j)*factorial(j) for j in range(min(x, y, m)+1)]
        out = [0]*min(m+1, len(coeff)+len(factor)-1)
        for i, a in enumerate(coeff):
            for j, b in enumerate(factor[:m+1-i]):
                out[i+j] += a*b
        coeff = out
    distinguished = [c * comb(A-j, m-j) * comb(B-j, m-j) * factorial(m-j)
                     for j, c in enumerate(coeff)]
    exact = [0]*(m+1)
    for j in reversed(range(len(distinguished))):
        exact[j] = distinguished[j] - sum(comb(h, j)*exact[h] for h in range(j+1, m+1))
    assert min(exact) >= 0 and sum(exact) == distinguished[0]
    return tuple(exact)


def check_support(x, y, m, low, high, switches):
    a, b = Counter(x), Counter(y)
    hist = tuple(sorted((a[t], b[t]) for t in a.keys() | b.keys()))
    counts = distribution(hist, m)
    support = {m-j for j, count in enumerate(counts) if count}
    assert switches in support
    predicted = set(range(low, high+1))
    if len(x) == len(y) == m:
        if len(hist) == 2:
            predicted = set(range(low, high+1, 2))
        elif low == 0:
            predicted.discard(1)
    assert support == predicted
    return len(support) < high-low+1


def partial(x, y, m):
    """Force exactly m real pairs via dummy observations on both sides."""
    size = len(x) + len(y) - m
    costs = np.zeros((size, size), dtype=int)
    costs[:len(x), :len(y)] = np.not_equal.outer(x, y)

    def optimize(sign):
        matrix = sign * costs
        matrix[len(x):, len(y):] = size+1  # no dummy-dummy assignments
        i, j = linear_sum_assignment(matrix)
        assert ((i < len(x)) & (j < len(y))).sum() == m
        return costs[i, j].sum()

    k = max(x.max(), y.max()) + 1
    tv = 1 - np.minimum(np.bincount(x, minlength=k)/len(x),
                        np.bincount(y, minlength=k)/len(y)).sum()
    return len(x), len(y), optimize(1), optimize(-1), tv


@lru_cache(None)
def expected_abs(net_plus, net_minus, m):
    # Subset polynomial. Grid entries count ways by (subset size, signed sum).
    counts = np.zeros((11, 21), dtype=np.int64)
    counts[0, 10] = 1
    for v in [1]*net_plus + [-1]*net_minus + [0]*(m-net_plus-net_minus):
        counts[1:] += np.roll(counts[:-1], v, axis=1)
    return counts[-1] @ np.abs(np.arange(-10, 11)) / counts[-1].sum()


def values(x, y):
    n = len(x)
    mismatch = np.not_equal.outer(x, y)
    low = mismatch[linear_sum_assignment(mismatch)].sum()
    high = mismatch[linear_sum_assignment(~mismatch)].sum()
    switches = mismatch.trace()
    dk = 0
    for t in set(x) | set(y):
        out = ((x == t) & (y != t)).sum()
        into = ((y == t) & (x != t)).sum()
        dk += expected_abs(int(out), int(into), n) / 20
    ik = switches / n / 10 + .9 * (mismatch.sum()-switches) / (n*(n-1))
    # Delete one respondent at a time. Use the overlap of counts for D.
    bins = max(x.max(), y.max())+1
    a, b = np.bincount(x, minlength=bins), np.bincount(y, minlength=bins)
    shared = np.minimum(a, b).sum()
    # An agreement removes exactly one shared count even if the totals differ.
    lost = np.where(x == y, 1, (a[x] <= b[x]).astype(int) + (b[y] <= a[y]))
    d_minus = 1 - (shared-lost)/(n-1)
    i_minus = (mismatch.sum()-mismatch.sum(0)-mismatch.sum(1)+mismatch.diagonal())/(n-1)**2
    brier = np.mean((.5*(d_minus+i_minus)-mismatch.diagonal())**2)
    return n, switches, low, high, low/n, switches/n, mismatch.mean(), high/n, dk, ik, brier


def verify(archive, edge_path, err_path):
    assert distribution(((1, 1), (1, 1)), 2) == (1, 0, 1)
    assert distribution(((1, 1), (1, 2)), 2) == (2, 2, 2)
    assert distribution(((1, 1),)*3, 3) == (2, 3, 0, 1)
    # Direct deletion control, in particular same-code pairs with unequal margins.
    x, y = np.array([0]*7 + [1]*3), np.array([0]*4 + [1]*6)
    direct = []
    for j in range(len(x)):
        a, b = np.delete(x, j), np.delete(y, j)
        D = np.abs(np.bincount(a) - np.bincount(b)).sum()/18
        I = np.not_equal.outer(a, b).mean()
        direct.append(((D+I)/2 - (x[j] != y[j]))**2)
    assert abs(np.mean(direct) - values(x, y)[-1]) < 1e-14
    frame, by_chip = join(archive)
    checks = []
    for (lang, row, col), sub in frame.groupby(["lang", "row", "col"]):
        if len(sub) >= 10:
            pair = f"{row}{col}-{row}{col%40+1}"
            x, y = sub.label_x.to_numpy(), sub.label_y.to_numpy()
            matched = values(x, y)
            m, switches, low, high = matched[:4]
            holes = check_support(x, y, m, low, high, switches)
            a, b = by_chip[lang, row, col], by_chip[lang, row, col % 40 + 1]
            all_responses = partial(a, b, m)
            if len(a) + len(b) > 2*m:
                assert not check_support(a, b, m, *all_responses[2:4], switches)
            checks.append((lang, pair, *matched, *all_responses, holes))
    columns = ["m", "switches", "minimum", "maximum", "D", "R", "I", "U", "D10", "I10", "Brier_H"]
    idx = ["language", "chips"]
    extra = ["A", "B", "lower_all", "upper_all", "tv_all", "holes"]
    results = pd.DataFrame(checks, columns=idx+columns+extra)
    results = results.groupby("language").filter(lambda t: len(t) >= 300).set_index(idx).sort_index()
    saved = pd.read_csv(edge_path, index_col=idx).sort_index()
    assert results.index.equals(saved.index)
    assert np.array_equal(results[columns[:4]], saved[columns[:4]])
    assert np.array_equal(results[extra[:4]], saved[extra[:4]])
    assert results.holes.equals(saved.holes)
    print("Count sets checked, gaps in", results.holes.sum(), "matched histograms")
    tol = 5.01e-9  # CSV to eight decimals
    rates = columns[4:-1] + ["tv_all"]
    delta = (results[rates] - saved[rates]).abs().max()
    print(len(results), "edges, identical integer results. Largest absolute errors", delta.to_dict())
    assert delta.max() < tol
    odd = results.index.get_level_values("language") % 2 == 1
    train, test = results[odd], results[~odd]
    w = 1/np.sqrt(train.groupby(level=0).R.transform("size").values)
    pred = dict(D=test.D, I=test.I, mid=(test.D+test.U)/2, H=(test.D+test.I)/2)
    for label, inputs in [("constant", []), ("reg_D", ["D"]), ("reg_DI", ["D", "I"])]:
        def design(t):
            return np.column_stack([np.ones(len(t))] + [t[k] for k in inputs])
        beta = np.linalg.lstsq(design(train)*w[:, None], train.R.values*w, rcond=None)[0]
        values_hat = design(test) @ beta
        pred[label] = np.clip(values_hat, test.D, test.U) if inputs else values_hat
    error = pd.DataFrame(pred, index=test.index).subtract(test.R, axis=0)
    losses = pd.concat([error.abs(), (error**2).add_prefix("sq_")], axis=1).groupby(level=0).mean()
    saved_errors = pd.read_csv(err_path, index_col="language")
    assert losses.index.equals(saved_errors.index)
    discrepancy = (losses - saved_errors[losses.columns]).abs().max().max()
    print("Test loss discrepancy", discrepancy, "test means", losses.mean().to_dict())
    assert discrepancy < tol
    brier = test.Brier_H.groupby(level=0).mean().mean()
    print("Leave-one-out H Brier", brier)
    assert abs(brier - 0.19317586) < tol


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain checks.")
    verify(*map(Path, sys.argv[1:]))
