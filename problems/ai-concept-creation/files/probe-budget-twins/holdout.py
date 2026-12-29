"""Fresh-block repeatability and score scaling stress test.

    python holdout.py > fresh.jsonl
    python holdout.py --summary
"""
import json
import sys
from pathlib import Path

from twins import design, train, normalized, ridge, sign, np

HISTORY = ("A", "B", "other", "partsA", "partsB", "random")
SIZES = (64, 4096)
SCALES = (1., .5, 2.)


def trial(seed):
    styles, x, r, batch, _, fit, test = design(seed)
    a, b, c, d = r.T
    labels = (np.stack((a, c), 1), np.stack((b, c), 1), np.stack((d, c), 1),
              x[:, :2], x[:, 2:4], None)
    rng = np.random.Generator(np.random.PCG64([seed, 512, 28]))
    initial = rng.normal(0, np.sqrt(2/14), (14, 512))
    out = {}
    for name, y in zip(HISTORY, labels):
        w = initial if y is None else train(x, y, batch, initial)[0]
        h = normalized(np.maximum(x @ w, 0.))
        records = []
        for n in SIZES:
            sub = fit[:n]
            v = ridge(h[sub], r[sub, :2])
            prediction = h[test] @ v
            truth = r[test, :2]
            count = (sign(prediction) == truth).sum(axis=0)
            loss = []
            for scale in SCALES:
                assert np.array_equal(sign(prediction * scale), sign(prediction))
                loss.append(((scale*prediction-truth)**2).mean(axis=0).tolist())
            records.append([count.tolist(), loss])
        out[name] = records
    return {"seed": seed, "styles": styles.tolist(), "data": out}


def summary():
    data = [json.loads(s) for s in Path(__file__).with_name(
        "fresh.jsonl").read_text(encoding="ascii").splitlines()]
    assert [b["seed"] for b in data] == list(range(291001, 291097))
    out = {}
    for i, size in enumerate(SIZES):
        d = {}
        for name in HISTORY:
            rows = [b["data"][name][i] for b in data]
            acc = np.array([r[0] for r in rows])/6144
            gaps = acc[:, 0]-acc[:, 1]
            d[name] = gaps
            loss = np.array([r[1] for r in rows])
            assert np.isfinite(loss).all()
            calls = np.where(gaps >= .1, 1, np.where(gaps <= -.1, -1, 0))

            def counts(v):
                return [int((v == s).sum()) for s in (1, -1, 0)]

            a, b = loss[:, :, 0], loss[:, :, 1]
            decisions = np.where((b >= 3*a) & (b > a), 1, np.where((a >= 3*b) & (a > b), -1, 0))
            out[f"{size}/{name}"] = {
                "accuracy": acc.mean(axis=0).tolist(), "accuracy_calls": counts(calls),
                "loss": loss.mean(axis=0).tolist(),
                "loss_calls": [counts(column) for column in decisions.T],
                "joint": [[int(((calls == u) & (decisions[:, 0] == v)).sum())
                           for v in (1, -1, 0)] for u in (1, -1, 0)],
                "scale_changes": (decisions[:, 1:] != decisions[:, :1]).sum(axis=0).tolist()}
        g = (d["A"]-d["B"])/2
        out[f"G{size}"] = float(g.mean())
        if i == 0:
            start = g.copy()
    diff = start - g
    rng = np.random.Generator(np.random.PCG64(15552))
    boot = diff[rng.integers(len(diff), size=(10000, len(diff)))].mean(axis=1)
    out["difference"] = [float(diff.mean()), *np.percentile(boot, [2.5, 97.5]).tolist()]
    print(json.dumps(out, allow_nan=False, indent=2))


if __name__ == "__main__":
    if "--summary" in sys.argv:
        summary()
    else:
        for s in range(291001, 291097):
            print(json.dumps(trial(s), allow_nan=False, separators=(",", ":")), flush=True)
