#!/usr/bin/env python3
"""Run one frozen panel in the official reader subprocess (CC BY 4.0).

The parent has the key. This side sees only the usual masked input. It
returns the primary answer list on stdout and writes blind auxiliary
predictions to an exclusive temporary file for the parent.
"""
from collections import Counter
import json
import math
import os
from pathlib import Path
import random
import sys

import reader as r


def assemble(groups):
    return {"given": groups[0], "choices": groups[1:]}


def divided(q):
    """Keep a common sentence-length parity across all six groups."""
    best = None
    for parity in (0, 1):
        groups = [[row for row in g if len(row[0]) % 2 == parity]
                  for g in [q["given"], *q["choices"]]]
        available = min(map(len, groups))
        if available and (best is None or available > best[0]):
            best = (available, parity, groups)
    if best is None:
        return None
    available, parity, groups = best
    n = max(i for i in (1, 2, 4) if i <= available)
    return parity, assemble([g[:n] for g in groups])


def mismatched(model):
    """Rotate joint profiles within frequency rank blocks, keep rates."""
    rng = random.Random(119)
    m = len(model["vocab"])
    index = list(range(m+1))
    for i in range(0, m, 20):
        block = list(range(i, min(m, i+20)))
        rng.shuffle(block)
        for a, b in zip(block, block[1:]+block[:1]):
            index[a] = b
    return {**model, "projection": model["projection"][:, index],
            "table": model["table"][index]}


VIEWS = {"near": lambda d: abs(d) <= 2, "far": lambda d: abs(d) > 2,
         "left": lambda d: d < 0, "right": lambda d: d > 0,
         "blank": lambda d: False}


def restrict(q, keep):
    def mask(t, i):
        return [[w if j == i or keep(j-i) else "□" for j, w in enumerate(t)], i]
    return assemble([[mask(*row) for row in g] for g in [q["given"], *q["choices"]]])


def reversal(q):
    return {"given": q["given"],
            "choices": [[[t[::-1], len(t)-1-i] for t, i in g] for g in q["choices"]]}


def regroup(q, rng):
    n = len(q["given"])
    rows = [row for g in [q["given"], *q["choices"]] for row in g]
    rng.shuffle(rows)
    return assemble([rows[i:i+n] for i in range(0, len(rows), n)])


def matched(q):
    """Hold the visible token count fixed per row per side.

    No position weights or learned features. The two token bags have
    identical sizes even when the same word occurs more than once.
    """
    views = [[], []]
    for g in [q["given"], *q["choices"]]:
        both = [Counter(), Counter()]
        for t, i in g:
            for side, seq in enumerate((t[:i][::-1], t[i+1:])):
                close = [w for w in seq[:2] if w not in r.MISSING]
                far = [w for w in seq[2:] if w not in r.MISSING]
                for a, b in zip(close, far):
                    both[0][side, a] += 1
                    both[1][side, b] += 1
        if not both[0]:
            return None
        for j, bag in enumerate(both):
            views[j].append(bag)
    out = []
    for given, *choices in views:
        scores = []
        for b in choices:
            num = math.fsum(math.sqrt(x*b[w]) for w, x in given.items())
            den = math.sqrt(sum(given.values())*sum(b.values()))
            scores.append(round(num/den, 12))
        out.append(scores)
    return out


def answers(qs):
    model = r.load()
    parity_models = [r.load("even"), r.load("odd")]
    wrong = mismatched(model)
    rng = random.Random(8137)
    for q in qs:
        x = r.features(q, model)
        z = r.score(x, model)
        predictions = {"full": int(z.argmax())}
        for key in r.SLICES:
            if key != "full":
                predictions[key] = int(r.score(x, model, key).argmax())
        predictions["mismatch"] = r.predict(q, wrong)
        for key, keep in VIEWS.items():
            predictions[key] = r.predict(restrict(q, keep), model)
        predictions["reverse"] = r.predict(reversal(q), model)
        predictions["regroup"] = r.predict(regroup(q, rng), model)
        part = divided(q)
        if part:
            parity, sub = part
            predictions["same"] = r.predict(sub, parity_models[parity])
            predictions["cross"] = r.predict(sub, parity_models[1-parity])
        yield predictions, z.tolist(), matched(q)


if __name__ == "__main__":
    entries = list(answers(json.load(sys.stdin)))
    output = Path(os.environ["ODDS_BLIND_FILE"]).resolve()
    if output.parent.parent != (r.HERE.parents[3]/".cache").resolve() or not (
            output.parent.name.startswith("odds-") and output.suffix == ".json"):
        raise ValueError("expected a new scratch file in the project cache")
    with output.open("x", encoding="utf-8") as f:
        json.dump(entries, f, allow_nan=False, separators=(",", ":"))
    json.dump([pred["full"] for pred, z, budgets in entries], sys.stdout)
