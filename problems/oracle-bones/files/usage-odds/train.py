#!/usr/bin/env python3
"""Fit only on answer options from historical papers 1..20. CC BY 4.0.

No official answer position, given group, target label or piece is consumed.
The default checks the frozen files. --build creates new files exclusively.
"""
from collections import Counter
import json
import random
import sys
import numpy as np

import reader as r

sys.path.insert(0, str(r.HERE.parents[1] / "tools"))
import exam


def options():
    return [q["choices"] for seed in range(1, 21)
            for q in exam.make(random.Random(seed))[0]]


def project(lines, vocab, freq):
    """Context profiles of common *visible* words, local and whole-row."""
    m = len(vocab)
    local = np.zeros((m, 4*(m+3)))
    whole = np.zeros((m, m+2))
    for t in lines:
        ids = [m if w in r.MISSING else vocab.get(w, m+1) for w in t]
        for i, word in enumerate(ids):
            if word >= m:
                continue
            for j, other in enumerate(ids):
                if j != i:
                    whole[word, other] += 1
            for slot, d in enumerate((-2, -1, 1, 2)):
                if 0 <= i+d < len(t):
                    local[word, slot*(m+3)+ids[i+d]] += 1/abs(d)
                elif abs(d) == 1:
                    local[word, slot*(m+3)+m+2] += 1
    views = []
    mass = np.sqrt(freq[:-1])
    for x in (local, whole):
        x = np.sqrt(x/x.sum(axis=1, keepdims=True))
        x -= np.average(x, axis=0, weights=mass)
        _, _, v = np.linalg.svd(np.sqrt(mass[:, None])*x, full_matrices=False)
        axes = v[:16]
        axes *= np.sign(axes[np.arange(len(axes)), abs(axes).argmax(1)])[:, None]
        z = x @ axes.T
        z /= np.sqrt((z*z).sum(axis=1, keepdims=True)+.04)
        views.append(np.vstack([z, np.zeros(z.shape[1])]))
    return np.stack(views)


def mixture_table(lines, vocab):
    """Mixtures of unigram distributions. No row pairs or labels."""
    mat = np.zeros((len(lines), len(vocab)+1))
    for i, row in enumerate(lines):
        for w in set(row)-r.MISSING:
            mat[i, vocab.get(w, -1)] += 1
    freq = mat.sum(axis=0)
    freq /= freq.sum()
    tables, priors = [], []
    for k in r.TOPICS:
        for seed in range(r.REPLICATES):
            rng = np.random.default_rng(seed)
            resp = rng.exponential(size=(len(lines), k))
            resp /= resp.sum(axis=1, keepdims=True)
            for _ in range(32):
                prior = (resp.sum(axis=0)+1)/(len(lines)+k)
                counts = mat.T @ resp + 40*freq[:, None]
                table = np.log(counts/counts.sum(axis=0, keepdims=True)/freq[:, None])
                scores = mat @ table + np.log(prior)
                resp = np.exp(scores-scores.max(axis=1, keepdims=True))
                resp /= resp.sum(axis=1, keepdims=True)
            tables.append(table)
            priors.append(np.log(prior))
    return np.concatenate(tables, axis=1), np.concatenate(priors)


def estimate(bank, cutoff):
    lines = sorted({tuple(row) for groups in bank for g in groups for row, i in g})
    count = Counter(w for t in lines for w in set(t)-r.MISSING)
    words = sorted((w for w in count if count[w] >= cutoff), key=lambda w: (-count[w], w))
    freq = np.array([count[w]/len(lines) for w in words]+[.001])
    vocab = dict(zip(words, range(len(words))))
    projection = project(lines, vocab, freq)
    table, prior = mixture_table(lines, vocab)
    print(f"{len(lines)} distinct masked lines, {len(vocab)} common tokens", flush=True)
    return {"vocab": words, "freq": freq.round(7).tolist(),
            "projection": projection.round(6).tolist(), "table": table.round(6).tolist(),
            "log_prior": prior.round(6).tolist()}


def split(bank):
    """Cut each option in two. All five options take turns as query."""
    for n in (1, 2, 4):
        for groups in bank:
            if min(map(len, groups)) < 2*n:
                continue
            candidates = [g[n:2*n] for g in groups]
            for y, group in enumerate(groups):
                yield {"given": group[:n], "choices": candidates}, y


def fit(x, y, cols):
    """Conditional softmax with mean NLL + ||w||²/120. Blockwise Newton."""
    w = np.zeros(len(cols))
    penalty = len(y)/60

    def evaluate(b, derivatives):
        loss = .5*penalty*(b@b)
        grad, hess = penalty*b, penalty*np.eye(len(b))
        for i in range(0, len(y), 192):
            a = x[i:i+192, :, cols]
            a = a - a[np.arange(len(a)), y[i:i+len(a)]][:, None, :]
            score = a @ b
            norm = np.logaddexp.reduce(score, axis=1)
            loss += norm.sum()
            if derivatives:
                p = np.exp(score-norm[:, None])
                avg = np.einsum("ij,ijk->ik", p, a)
                grad += avg.sum(axis=0)
                second = (p[:, :, None]*a).reshape(-1, len(b)).T @ a.reshape(-1, len(b))
                hess += second - avg.T @ avg
        return loss, grad, hess

    for _ in range(20):
        before, grad, hess = evaluate(w, True)
        step = np.linalg.solve(hess, grad)
        if np.linalg.norm(step) < 1e-8:
            return w.round(9).tolist()
        for _ in range(15):
            if evaluate(w-step, False)[0] <= before+1e-10:
                w -= step
                break
            step *= .5
    raise ArithmeticError("optimizer did not converge")


def train(groups, parity):
    bank = groups if parity is None else [
        [[row for row in g if len(row[0]) % 2 == parity] for g in choices]
        for choices in groups]
    data = estimate(bank, 40 if parity is None else 20)
    model = r.arrays(data)
    total = sum(1 for _ in split(bank))
    x = np.empty((total, 5, len(r.SLICES["full"])))
    y = np.empty(total, dtype=int)
    sizes = Counter()
    for i, (item, label) in enumerate(split(bank)):
        x[i] = r.features(item, model)
        y[i] = label
        sizes[len(item["given"])] += 1
    print("split examples", dict(sizes), flush=True)
    for name, cols in r.SLICES.items():
        if name == "full" or parity is None:
            data[name] = fit(x, y, cols)
    return data


def main(build):
    groups = options()
    for name, parity in (("model", None), ("even", 0), ("odd", 1)):
        file = r.HERE / (name + ".json")
        if build and file.exists():
            raise FileExistsError(file.name)
        print(name, flush=True)
        data = train(groups, parity)
        if build:
            with file.open("x", encoding="utf-8", newline="\n") as stream:
                json.dump(data, stream, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
                stream.write("\n")
        else:
            orig = json.loads(file.read_text(encoding="utf-8"))
            if orig.keys() != data.keys() or orig["vocab"] != data["vocab"]:
                raise ValueError("model schema or vocabulary changed")
            for k in data.keys()-{"vocab"}:
                np.testing.assert_allclose(data[k], orig[k], atol=2e-6, rtol=0)
            print("parameters agree to 2e-6", flush=True)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--build"]):
        raise SystemExit("train.py [--build]")
    main(bool(sys.argv[1:]))
