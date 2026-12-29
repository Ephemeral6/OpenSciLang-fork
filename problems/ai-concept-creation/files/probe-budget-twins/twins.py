"""Paired neural exposure calibration, independent of repository code.

    python -I twins.py --seed 290001 > sample.jsonl
    python -I twins.py > blocks.jsonl

Writes one JSON object per (seed, width). Numeric work is on one CPU thread.
"""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
import json
import sys
import time
from itertools import combinations

import numpy as np

BUDGETS = (4, 16, 64, 256, 1024, 4096)
COLORS = (0.0, 0.25, 0.5, 1.0, 2.0)
LAM = 1.e-4
HISTORIES = ("A", "-A", "B", "partsA", "partsB", "other")
CONTROLS = ("random", "raw", "pairs")
STEPS, BATCH = 256, 128
WIDTHS = (64, 512)


def sign(v):
    return np.where(v >= 0, 1, -1)


def design(seed):
    """Return a split into style groups. Enumerate every binary input exactly once."""
    rng = np.random.Generator(np.random.PCG64(seed))
    styles = rng.permutation(64)
    ids = (styles[:, None] * 256 + np.arange(256)[None, :]).ravel()
    assert np.array_equal(np.sort(ids), np.arange(16384))
    x = (((ids[:, None] >> np.arange(14)) & 1) * 2 - 1).astype(np.float64)
    rules = x[:, :8:2] * x[:, 1:8:2]
    pre, demo, pool, test = np.split(np.arange(len(ids)), [3072, 5120, 10240])
    batches = rng.integers(0, len(pre), size=(STEPS, BATCH))
    demo = demo[rules[demo, 0] == rules[demo, 1]]
    assert (len(pre), len(demo), len(pool), len(test)) == (3072, 1024, 5120, 6144)
    assert np.all(rules[demo, 0] == rules[demo, 1])
    fit = rng.permutation(pool)[:max(BUDGETS)]
    return styles, x, rules, batches, demo, fit, test


def train(x, y, batches, initial):
    """A bias-free MLP. Adam minimizes the mean over rows and the two outputs."""
    w = initial.copy()
    v = np.zeros((w.shape[1], 2))
    params = (w, v)
    m = [np.zeros_like(p) for p in params]
    s = [np.zeros_like(p) for p in params]
    for t, batch in enumerate(batches, 1):
        xb = x[batch]
        z = np.maximum(xb @ w, 0.)
        dy = (z @ v - y[batch]) / len(batch)
        dw = xb.T @ ((dy @ v.T) * (z > 0))
        dv = z.T @ dy
        for k, (p, g) in enumerate(zip(params, (dw, dv))):
            m[k] *= 0.9
            m[k] += 0.1 * g
            s[k] *= 0.999
            s[k] += 0.001 * g * g
            p -= 0.01 * (m[k] / (1 - 0.9**t)) / (np.sqrt(s[k] / (1 - 0.999**t)) + 1.e-8)
    assert np.isfinite(w).all() and np.isfinite(v).all()
    return w, v


def normalized(h):
    norms = np.linalg.norm(h, axis=1, keepdims=True)
    norms[norms == 0] = 1.
    return h / norms


def ridge(h, target):
    """Primal or dual solution of average squared loss plus LAM times squared norm."""
    n, p = h.shape
    if p <= n:
        gram = h.T @ h
        gram.flat[::p+1] += n * LAM
        w = np.linalg.solve(gram, h.T @ target)
    else:
        gram = h @ h.T
        gram.flat[::n+1] += n * LAM
        w = h.T @ np.linalg.solve(gram, target)
    err = h.T @ (h @ w - target) / n + LAM * w
    if not np.max(np.abs(err)) < 1.e-9:
        raise ArithmeticError("ridge residual")
    return w


def measure(h, rules, demo, fit, test, explicit=False):
    """One frozen encoder. No A/B-specific probe sees the demonstration or test labels."""
    h = normalized(h)
    assert np.max(np.linalg.norm(h, axis=1)) < 1. + 1.e-12
    y = rules[test, :2]
    a, b = y.T
    agree = a == b
    assert int(agree.sum()) == 3072
    truth = rules[demo, 0]
    u = ridge(h[demo], truth)
    latent = h[test] @ u
    q = float(np.mean((h[demo] @ u - truth)**2) + LAM * (u @ u))
    assert LAM / (1 + LAM) - 1.e-12 <= q <= 1. + 1.e-12
    ret = {"q": round(q, 12), "colors": [], "probes": []}
    for c in COLORS:
        # Direct augmented solve. Also check against profiling out the last weight.
        v = ridge(np.column_stack((h[demo], c*truth)), truth)
        score = h[test] @ v[:-1]
        bias = c * v[-1]
        coef = LAM / (LAM + c*c*q)
        assert np.allclose(score, latent * coef, atol=1.e-9, rtol=1.e-9)
        assert abs(bias - (1. - coef)) < 1.e-9
        on, off = (score + bias*a)[agree], (score - bias*a)[agree]
        ret["colors"].append([int((sign(on) == a[agree]).sum()),
                              int((sign(off) == a[agree]).sum()),
                              round(float(np.mean((on-a[agree])**2)), 12),
                              round(float(np.mean((off-a[agree])**2)), 12),
                              round(float(bias - np.abs(score).max()), 12)])
        if c == 2.:
            assert bias > np.abs(score).max()
            ret["erase_a"] = int((sign(score[~agree]) == a[~agree]).sum())
            ret["erase_ties"] = int(np.sum(score[~agree] == 0))
            ret["erase_flip"] = int(np.sum(sign(score) != sign(latent)))
            ret["erase_margin"] = round(float(np.mean(score[~agree]*a[~agree])), 12)
    for budget in BUDGETS:
        ix = fit[:budget]
        # Averaging over +/- colors removes cross terms. The fitted color weight is zero.
        v = ridge(h[ix], rules[ix, :2])
        if explicit:
            mat = np.column_stack((np.tile(h[ix], (2, 1)), np.repeat([2., -2.], budget)))
            v2 = ridge(mat, np.tile(rules[ix, :2], (2, 1)))
            assert np.max(np.abs(v2[-1])) < 1.e-10
            assert np.max(np.abs(v2[:-1] - v)) < 1.e-8
        scores = h[test] @ v
        correct = sign(scores) == y
        good = correct[agree].sum(axis=0).tolist()
        bad = correct[~agree].sum(axis=0).tolist()
        mse = np.mean((scores - y)**2, axis=0).round(10).tolist()
        ret["probes"].append([*good, *bad, *mse])
    return ret


def block(seed, width):
    styles, x, r, batches, demo, fit, test = design(seed)
    a, b, c, d = r.T
    labels = (np.column_stack((a, c)), np.column_stack((-a, c)),
              np.column_stack((b, c)), x[:, :2], x[:, 2:4], np.column_stack((d, c)))
    rng = np.random.Generator(np.random.PCG64([seed, width, 28]))
    initial = rng.normal(0, np.sqrt(2/14), (14, width))
    explicit = seed in (280001, 290001)
    runs = {}
    for key, y in zip(HISTORIES, labels):
        w, v = train(x, y, batches, initial)
        if key == "A":
            original = w, v
        if key == "-A":
            assert np.array_equal(w, original[0])
            assert np.array_equal(v, original[1] * np.array([-1., 1.]))
        h = np.maximum(x @ w, 0.)
        result = measure(h, r, demo, fit, test, explicit)
        result["old"] = (sign(h[test] @ v) == y[test]).sum(axis=0).tolist()
        runs[key] = result
    assert runs["A"] == runs["-A"]
    runs["random"] = measure(np.maximum(x @ initial, 0.), r, demo, fit, test, explicit)
    runs["raw"] = measure(x, r, demo, fit, test, explicit)
    i, j = np.asarray(list(combinations(range(14), 2))).T
    runs["pairs"] = measure(x[:, i]*x[:, j], r, demo, fit, test, explicit)
    return {"seed": seed, "width": width, "styles": styles.tolist(), "runs": runs}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, nargs="+", default=list(range(290001, 290065)))
    ap.add_argument("--width", type=int, nargs="+", choices=WIDTHS, default=WIDTHS)
    args = ap.parse_args()
    tic = time.monotonic()
    print("NumPy", np.__version__, "Python", sys.version.split()[0], file=sys.stderr)
    for seed in args.seed:
        for width in args.width:
            print(json.dumps(block(seed, width), separators=(",", ":"), allow_nan=False),
                  flush=True)
        print(seed, round(time.monotonic() - tic, 2), file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
