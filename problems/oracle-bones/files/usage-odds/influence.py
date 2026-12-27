"""Post-evaluation sensitivity to target removal using only archived counts.
No model, question generator, corpus, answers or individual predictions.
Run Python 3.9 or later, standard library only.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from fractions import Fraction as F
from itertools import combinations, accumulate
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LABELS = ("D1", "D2", "D4", "D8", "U1", "U2", "U4", "U8")
if not __debug__:
    raise RuntimeError("Assertions required")


def minimum(items):
    """One cell. Return the exact lower envelope for every number removed."""
    by_size = {}
    for n, delta in items:
        assert n > 0 and abs(delta) <= n
        by_size.setdefault(n, []).append(delta)
    # The reliability benchmark distributes questions almost evenly.
    assert 1 <= len(by_size) <= 2
    packed = [
        (n, list(accumulate(sorted(ds), initial=0)))
        for n, ds in sorted(by_size.items())
    ]
    if len(packed) == 1:
        packed.append((0, [0]))
    (a, u), (b, v) = packed
    opt = [None] * len(items)
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            if i + j:
                dropped = len(items) - i - j
                val = F(x + y, a * i + b * j)
                if opt[dropped] is None or val < opt[dropped]:
                    opt[dropped] = val
    assert all(x is not None for x in opt)
    # Independent exchange check on the original targets. For optimum f,
    # min over all survivors of sum(delta - f*n) must be exactly zero.
    for k, f in enumerate(opt):
        costs = sorted(d * f.denominator - f.numerator * n for n, d in items)
        assert sum(costs[: len(items) - k]) == 0
    return opt


def combine(curves):
    """Minimize the sum of cell differences with all cells represented."""
    scores = [(F(0), ())]
    for opt in curves:
        next_scores = [None] * (len(scores) + len(opt) - 1)
        for i, (u, counts) in enumerate(scores):
            for j, v in enumerate(opt):
                item = (u + v, counts + (j,))
                if next_scores[i + j] is None or item < next_scores[i + j]:
                    next_scores[i + j] = item
        scores = next_scores
    return [(x / len(curves), counts) for x, counts in scores]


def test():
    # A large absolute gain alone does not select the worst dropout.
    sample = [(3, 1), (4, 1), (4, -2), (3, 0), (4, 2)]
    for data in [
        sample,
        [(3, 3), (4, 3), (4, -1)],
        [(4, -2), (4, -3), (4, 0)],
        [(7, 2)],
    ]:
        exact = minimum(data)
        for k, f in enumerate(exact):
            brute = min(
                F(sum(d for n, d in keep), sum(n for n, d in keep))
                for keep in combinations(data, len(data) - k)
            )
            assert f == brute
    assert minimum([(3, 3), (4, 3), (4, -1)])[1] == F(2, 8)
    assert combine([[F(1), F(0)], [F(2), F(0)]]) == [
        (F(3, 2), (0, 0)),
        (F(1, 2), (0, 1)),
        (F(0), (1, 1)),
    ]


def pct(f):
    return f"{float(100 * f):+.6f}"


def report(data):
    curves = []
    raw = []
    mult = []
    print("cell targets delta_pp equal_target_pp worst_drop1_pp first_nonpositive")
    for label in LABELS:
        cell = data[label]
        table = cell["strata"]["all"]
        assert table["keys"][:5] == ["n", "base", "main", "gain", "loss"]
        rows = [(n, main - base) for n, base, main, *rest in table["clusters"]]
        assert len(rows) == cell["pool"] and sum(n for n, d in rows) == 600
        curve = minimum(rows)
        rates = [F(d, n) for n, d in rows]
        equal = sum(rates) / len(rates)
        print(
            label,
            len(rows),
            pct(curve[0]),
            pct(equal),
            pct(curve[1]),
            next((i for i, u in enumerate(curve) if u <= 0), None),
        )
        curves.append(curve)
        raw.extend(rates)
        mult.append(equal)

    result = combine(curves)
    k = next(i for i, (f, _) in enumerate(result) if f <= 0)
    print("equal targets overall", pct(sum(raw) / len(raw)))
    print("equal cells, equal targets within cells", pct(sum(mult) / len(mult)))
    print("drop k, worst delta in pp, exact unscaled fraction, counts in table order")
    for i in sorted({0, 1, 5, 10, k - 1, k}):
        val, counts = result[i]
        assert sum(counts) == i
        assert val == sum(c[m] for c, m in zip(curves, counts)) / 8
        print(i, pct(val), val, *counts)

    # Also allow the same relative deletion budget in each cell.
    def fixed(r):
        delta = F(0)
        dropped = 0
        for c in curves:
            v, i = min((v, i) for i, v in enumerate(c) if i <= r * len(c))
            delta += v
            dropped += i
        return delta / 8, dropped

    ratios = sorted(set(F(i, len(c)) for c in curves for i in range(len(c))))
    j = next(i for i, r in enumerate(ratios) if fixed(r)[0] <= 0)
    for r in sorted({F(".05"), F(".1"), ratios[j - 1], ratios[j]}):
        v, i = fixed(r)
        print("per-cell cap", r, "dropped", i, "worst pp", pct(v))


if __name__ == "__main__":
    test()
    root = HERE if len(sys.argv) == 1 else Path(sys.argv[1])
    raw = (root / "results.json").read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "c8d08d4653bdffda5fb0327322af2fe4e4ab49c036bc8cb661f400179e0e5aa9"
    )
    results = json.loads(raw)
    assert (
        hashlib.sha256((root / "frozen.json").read_bytes()).hexdigest()
        == results["frozen"]
    )
    for number in ("1", "2"):
        print("set", number)
        report(results["sets"][number])
