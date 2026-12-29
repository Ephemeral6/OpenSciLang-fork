"""Positive-scaling sensitivity, with an independent round of training.

    python scale.py > scales.jsonl
    python scale.py --summary
"""
import json
import sys
from pathlib import Path

from twins import design, train, normalized, ridge, sign, np
from holdout import HISTORY


def residual(s, y):
    q = np.mean(s**2, axis=0)
    p = np.mean(s*y, axis=0)
    denominator = np.where(q > 0, q, 1.)
    factor = np.maximum(0., p)/denominator
    loss = np.mean((factor*s-y)**2, axis=0)
    assert np.allclose(loss, 1.-np.maximum(p, 0.)**2/denominator, rtol=0., atol=1.e-10)
    return loss.tolist()


def call(pair):
    a, b = pair
    if b >= 3*a and b > a:
        return 1
    if a >= 3*b and a > b:
        return -1
    return 0


def test(seed, width):
    _, x, r, batch, _, fit, test_rows = design(seed)
    a, b, c, d = r.T
    labels = (np.stack((a, c), 1), np.stack((b, c), 1), np.stack((d, c), 1),
              x[:, :2], x[:, 2:4], None)
    rng = np.random.Generator(np.random.PCG64([seed, width, 28]))
    initial = rng.normal(0, np.sqrt(2/14), (14, width))
    out = {}
    for name, y in zip(HISTORY, labels):
        w = initial if y is None else train(x, y, batch, initial)[0]
        h = normalized(np.maximum(x @ w, 0.))
        v = ridge(h[fit], r[fit, :2])
        pred = h[test_rows] @ v
        truth = r[test_rows, :2]
        channels = [pred, pred*np.array([.5, 2.]), sign(pred)]
        out[name] = [residual(s, truth) for s in channels]
    return {"seed": seed, "width": width, "data": out}


def counts(rows):
    return [rows.count(v) for v in (1, -1, 0)]


def summary():
    fresh = [json.loads(s) for s in Path(__file__).with_name(
        "fresh.jsonl").read_text(encoding="ascii").splitlines()]
    assert len(fresh) == 96
    for name in HISTORY:
        values = []
        for row in fresh:
            one, half, two = np.array(row["data"][name][1][1])
            q = (two - 2*one + 1)/2
            p = (q + 1 - one)/2
            assert np.max(np.abs(half - (1. - p + q/4))) < 1.e-9 and q.min() > 0
            values.append(call(1. - np.maximum(p, 0.)**2/q))
        print("Retrospective", name, counts(values))
    data = [json.loads(s) for s in Path(__file__).with_name(
        "scales.jsonl").read_text(encoding="ascii").splitlines()]
    assert len(data) == 144
    for width in (64, 256, 512):
        blocks = [r for r in data if r["width"] == width]
        assert [r["seed"] for r in blocks] == list(range(292001, 292049))
        for name in HISTORY:
            values = np.array([r["data"][name] for r in blocks])
            err = np.max(np.abs(values[:, 0]-values[:, 1]))
            decisions = [[call(pair) for pair in channel] for channel in values.transpose(1, 0, 2)]
            print(width, name, *map(counts, decisions), "maxgap", float(err))
            assert decisions[0] == decisions[1] and err < 1.e-10


if __name__ == "__main__":
    if "--summary" in sys.argv:
        summary()
    else:
        for s in range(292001, 292049):
            for w in (64, 256, 512):
                print(json.dumps(test(s, w), allow_nan=False, separators=(",", ":")), flush=True)
