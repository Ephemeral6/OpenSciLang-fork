#!/usr/bin/env python3
"""Algebraic, perturbation and interface tests. Uses only development data.
CC BY 4.0. No set 2 or historical paper after 20 is generated here.
"""
import itertools
import json
import math
import random
import subprocess
import sys

import numpy as np

import reader as r
import evaluate
import panel
import train


def logbeta(a, b):
    return math.lgamma(a) + math.lgamma(b) - math.lgamma(a+b)


def arithmetic():
    def reference(n, x, y, p, s):
        a, b = p*s, (1-p)*s
        return (logbeta(a+x+y, b+2*n-x-y) + logbeta(a, b)
                - logbeta(a+x, b+n-x) - logbeta(a+y, b+n-y))
    for n in (1, 2, 4, 8):
        for p, s in ((.0002, 3), (.2, 15), (.25, 3)):
            for x, y in itertools.product(range(n+1), repeat=2):
                direct = reference(n, x, y, p, s)-reference(n, 0, 0, p, s)
                assert abs(direct-r.evidence(n, x, y, p, s)) < 1e-10
    assert r.evidence(2, 2, 2, .01, 3) > r.evidence(2, 2, 2, .25, 3)
    assert r.evidence(2, 2, 0, .01, 3) < 0
    # One-feature softmax with a known stationary equation.
    a = np.zeros((203, 5, 1))
    a[:, 0] = 1
    b = train.fit(a, np.zeros(len(a), dtype=int), [0])[0]
    assert abs(b/60-4/(math.exp(b)+4)) < 1e-8


def renamed(q, keep):
    aliases = {}
    def token(w):
        return w if w in keep or w in r.MISSING else aliases.setdefault(w, f"@{len(aliases)}")
    return panel.assemble([[[list(map(token, t)), i] for t, i in g]
                           for g in [q["given"], *q["choices"]]])


def check():
    arithmetic()
    m = r.load()
    # Different names and different insert positions. Every answer index
    # occurs equally many times under the 120 permutations.
    cases = [[[["L"+str(i), "◎", "R"+str(i)], 1]] for i in range(5)]
    for order in itertools.permutations(range(5)):
        q = panel.assemble([cases[0]] + [cases[j] for j in order])
        assert r.predict(q, m) == order.index(0)
    # One visible near word, two far words on the same side. Pair with
    # the closest far word only. Neither distance nor the extra word counts.
    demo = [[["X", "A", "□", "P", "◎"], 4]]
    distractor = [[["X", "A", "□", "Q", "◎"], 4]]
    sub = panel.assemble([demo, demo]+[distractor]*4)
    assert panel.matched(sub) == [[1., 0., 0., 0., 0.], [1.]*5]
    assert panel.matched(q) is None
    tie = panel.assemble([cases[0]]*6)
    assert r.predict(tie, m) == 0
    qs, key, clusters, pool = evaluate.historical(1)
    assert (qs, key) == train.exam.make(random.Random(1))
    assert pool >= len(set(clusters)) == len(qs)
    for q in qs[:24]:
        rel = evaluate.rel
        scores = [x+y for x, y in zip(rel.scores(q, rel.neighbours), rel.scores(q, rel.whole))]
        assert scores.index(max(scores)) == rel.combined(q)
        x = r.features(q, m)
        assert np.isfinite(x).all()
        assert x.shape == (5, 99)
        # Choice permutation, reordering rows, irrelevant metadata.
        other = panel.assemble([q["given"][::-1]] + [g[::-1] for g in q["choices"][::-1]])
        other.update(piece="irrelevant", answer=42)
        np.testing.assert_allclose(x, r.features(other, m)[::-1], atol=1e-9, rtol=0)
        np.testing.assert_allclose(x, r.features(renamed(q, m["vocab"]), m), atol=1e-9, rtol=0)
        z = r.features(renamed(q, set()), m)
        assert np.array_equal(r.score(x, m, "anonymous"), r.score(z, m, "anonymous"))
        changed = panel.assemble([[[[v if j == pos or v != "◎" else "□" for j, v in enumerate(t)],
                                    pos] for t, pos in g] for g in [q["given"], *q["choices"]]])
        assert np.array_equal(x, r.features(changed, m))
        part = panel.divided(q)
        if part:
            p, sub = part
            assert all(len(t) % 2 == p for g in [sub["given"], *sub["choices"]] for t, i in g)
    # Same prediction in the official JSON reader and in the diagnostic panel.
    stream = qs[:5]+qs[4::-1]
    result = subprocess.run([sys.executable, str(r.HERE/"reader.py")],
                            input=json.dumps(stream), capture_output=True, text=True, check=True)
    got = json.loads(result.stdout)
    assert got == got[::-1]
    assert got == [pred["full"] for pred, z, budgets in panel.answers(stream)]
    print("OK: log ratios, fit, all 120 option orders, ties, paper identity,")
    print("row and batch order, extra masks, renaming, parity and JSON interface.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("use Python without -O")
    check()
