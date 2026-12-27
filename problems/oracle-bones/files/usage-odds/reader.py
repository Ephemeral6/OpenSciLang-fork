#!/usr/bin/env python3
"""Five-way matching on masked contexts only. dainuofei, CC BY 4.0.

stdin/stdout follow tools/reliability.py. Only the local frozen arrays are
read. No question ID, target identity, answer key, corpus, or batch features.
"""
from collections import Counter
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MISSING = {"□", "◎"}
TOPICS = (6, 16, 32)
REPLICATES = 3
# 13 lexical channels x 4, 2 shape channels, 2 views x 2 scores x 9
# positions, then 3 mixture sizes x 3 smoothing strengths.
SLICES = {
    "anonymous": [4*i+1 for i in range(13)] + [52, 53],
    "tokens": list(range(54)),
    "profiles": list(range(90)),
    "full": list(range(99)),
}


def arrays(data):
    return {k: np.array(v, dtype=float) if k != "vocab" else
            {w: i for i, w in enumerate(v)} for k, v in data.items()}


def load(name="model"):
    return arrays(json.loads((HERE / (name + ".json")).read_text(encoding="utf-8")))


def log_rise_ratio(c, x, y):
    """log [(c)_(x+y) / ((c)_x (c)_y)] for rising factorials."""
    lo, hi = min(x, y), max(x, y)
    return math.fsum(math.log1p(hi / (c + i)) for i in range(lo))


@lru_cache(maxsize=32768)  # scalar arguments only, never a word or row
def evidence(n, x, y, p, strength):
    """Beta-binomial shared-vs-independent log BF, offset at x=y=0."""
    a, b = p*strength, (1-p)*strength
    return (log_rise_ratio(a, x, y) + log_rise_ratio(b, n-x, n-y)
            - log_rise_ratio(b, n, n))


def observe(q, vocab):
    """Extract statistics from one question. A token is one list element."""
    groups = [q["given"], *q["choices"]]
    n = len(groups[0])
    if len(groups) != 6 or not n or any(len(g) != n for g in groups):
        raise ValueError("expected six equally sized, nonempty groups")
    bags = [[Counter() for _ in groups] for _ in range(15)]
    # Additional row for all rare or unseen context tokens.
    positions = np.zeros((9, 6, len(vocab)+1))
    sentences = np.zeros((6*n, len(vocab)+1))
    for row, group in enumerate(groups):
        for j, (t, i) in enumerate(group):
            if not (0 <= i < len(t) and t[i] == "◎"):
                raise ValueError("bad mask position")
            visible = set()
            for side, seq in enumerate((t[:i][::-1], t[i+1:])):
                obs = [(d, w) for d, w in enumerate(seq, 1) if w not in MISSING]
                words = {w for d, w in obs}
                visible.update(words)
                for d, w in obs:
                    key = vocab.get(w, -1)
                    if d <= 3:
                        bags[2*(d-1)+side][row][w] += 1
                    slot = 2*(d-1)+side if d <= 2 else 6+side
                    for h in (slot, 4+side, 8):
                        positions[h, row, key] += 1
                bags[6+side][row].update(words)
                bags[8+side][row].update({w for d, w in obs if d > 2})
                if obs:
                    bags[10+side][row][obs[0][1]] += 1
                bags[13][row][side, min(3, len(seq))] += 1
                bags[14][row][side, min(3, len(obs))] += 1
            bags[12][row].update(visible)
            for w in visible:
                sentences[row*n+j, vocab.get(w, -1)] += 1
    return n, bags, positions, sentences


def direct(n, bags, vocab, freq):
    """Each individual event occurs at most once per row and channel."""
    out = []
    for slot, (given, *choices) in enumerate(bags):
        divisor = 1 if slot == 12 else 2 if 6 <= slot < 10 else 5
        features = []
        for other in choices:
            terms = []
            for w in given.keys() | other.keys():
                x, y = given[w], other[w]
                if slot >= 13:
                    terms.append([evidence(n, x, y, .25, 3)])
                else:
                    p = float(freq[vocab.get(w, -1)]) / divisor
                    terms.append([evidence(n, x, y, p, 3),
                                  evidence(n, x, y, .01, 3),
                                  evidence(n, x, y, p, 15),
                                  -math.sqrt(x*y)*math.log(p)])
            result = [math.fsum(a) for a in zip(*terms)] if terms else [0.]*4
            if slot < 13:
                norm = math.sqrt(sum(given.values()) * sum(other.values()))
                result[-1] *= n / max(n, norm)
            features.append(result)
        out.append(np.array(features))
    return np.concatenate(out, axis=1)


def profiles(n, positions, projection):
    # Two transfer views. There is no learned feature for a rare word.
    m = np.sqrt(np.maximum(1., positions.sum(axis=2, keepdims=True)))
    out = []
    for basis in projection:
        s = positions @ basis
        u = s / np.sqrt((s*s).sum(2, keepdims=True) + .0001)
        v = s / m
        out.extend([(u[:, :1] * u[:, 1:]).sum(2) * n**.6,
                    -np.linalg.norm(v[:, :1] - v[:, 1:], axis=2) * math.sqrt(n)])
    return np.concatenate(out).T


lgamma = np.vectorize(math.lgamma, otypes=[float])


def mixtures(n, sentences, table, log_prior):
    """Fractional counts of sentence components, with a Dirichlet score.

    Totals are n for every group. Omit terms common to all five choices.
    """
    scores = sentences @ table + log_prior
    first, out = 0, []
    for k in TOPICS:
        end = first + REPLICATES*k
        z = scores[:, first:end].reshape(len(scores), REPLICATES, k)
        post = np.exp(z-z.max(2, keepdims=True))
        post /= post.sum(2, keepdims=True)
        count = post.reshape(6, n, REPLICATES, k).sum(axis=1)
        pi = np.exp(log_prior[first:end]).reshape(1, REPLICATES, k)
        for strength in (.3, 3., 30.):
            h = strength*pi
            marg = lgamma(count+h)
            shared = lgamma(count[:1]+count[1:]+h)
            out.append((shared-marg[:1]-marg[1:]+lgamma(h)).sum(2).mean(1))
        first = end
    return np.stack(out, axis=1)


def features(q, model):
    n, bags, pos, lines = observe(q, model["vocab"])
    return np.concatenate([direct(n, bags, model["vocab"], model["freq"]),
                           profiles(n, pos, model["projection"]),
                           mixtures(n, lines, model["table"], model["log_prior"])],
                          axis=1)


def score(x, model, variant="full"):
    return np.round(x[:, SLICES[variant]] @ model[variant], 9)


def predict(q, model):
    return int(score(features(q, model), model).argmax())


if __name__ == "__main__":
    frozen = load()
    json.dump([predict(q, frozen) for q in json.load(sys.stdin)], sys.stdout)
