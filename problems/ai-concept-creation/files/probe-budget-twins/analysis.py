"""Read blocks.jsonl (one per width and seed). Print metrics without retraining."""
import argparse
import json
from pathlib import Path

import numpy as np

N = (4, 16, 64, 256, 1024, 4096)
COLOR = (0., 0.25, 0.5, 1., 2.)
KEYS = ("A", "-A", "B", "partsA", "partsB", "other", "random", "raw", "pairs")


def summarize(data, width, samples):
    blocks = [b for b in data if b["width"] == width]
    blocks.sort(key=lambda x: x["seed"])
    assert [b["seed"] for b in blocks] == list(range(290001, 290065))
    assert all(sorted(b["styles"]) == list(range(64)) for b in blocks)
    assert all(set(b["runs"]) == set(KEYS) for b in blocks)
    assert all(b["runs"]["A"] == b["runs"]["-A"] for b in blocks)
    runs = [b["runs"] for b in blocks]

    def interval(x):
        resampled = x[samples].mean(axis=1)
        return np.round([x.mean(), *np.percentile(resampled, [2.5, 97.5])], 7).tolist()

    def call(d):
        return {"A": int((d >= .10).sum()), "B": int((d <= -.10).sum()),
                "?": int((np.abs(d) < .10).sum())}

    out, scores = {}, {}
    for key in KEYS:
        sub = [b[key] for b in runs]
        p = np.asarray([b["probes"] for b in sub])
        assert p.shape == (64, len(N), 6)
        assert np.all((0 <= p[:, :, :4]) & (p[:, :, :4] <= 3072))
        assert np.all(np.isfinite(p))
        # Each test style has exactly half agreement and half conflict rows.
        score = (p[:, :, :2]+p[:, :, 2:4])/6144.
        scores[key] = score
        a = np.asarray([b["erase_a"] for b in sub])/3072.
        margins = np.asarray([b["erase_margin"] for b in sub])
        colors = np.asarray([b["colors"] for b in sub])
        assert np.all(colors[:, -1, 0] == 3072) and np.all(colors[:, -1, 1] == 0)
        assert colors[:, -1, 4].min() > 0
        old = {}
        if "old" in sub[0]:
            o = np.array([b["old"] for b in sub])
            old = {"mean": (o.mean(axis=0)/6144).round(7).tolist(),
                   "min": (o.min(axis=0)/6144).round(7).tolist(),
                   "nonperfect": (o < 6144).sum(axis=0).tolist()}
        out[key] = {
            "old": old,
            "erase": {"mean_A": interval(a), "calls": call(2*a-1),
                      "tie_count": sum(b["erase_ties"] for b in sub),
                      "numerical_sign_flips": sum(b["erase_flip"] for b in sub),
                      "mean_margin_A": interval(margins)},
            "colors": {str(c): {
                "acc": (colors[:, j, :2].mean(axis=0)/3072).round(8).tolist(),
                "loss": colors[:, j, 2:4].mean(axis=0).round(12).tolist(),
                "worst_margin": float(colors[:, j, 4].min())}
                for j, c in enumerate(COLOR)},
            "readout": {str(n): {"A": interval(score[:, j, 0]), "B": interval(score[:, j, 1]),
                      "calls": call(score[:, j, 0] - score[:, j, 1]),
                      "at90": (score[:, j, :] >= .9).sum(axis=0).tolist(),
                      "perfect": (score[:, j, :] == 1.).sum(axis=0).tolist(),
                      "agreement": (p[:, j, :2].mean(axis=0)/3072.).round(7).tolist(),
                      "conflict": (p[:, j, 2:4].mean(axis=0)/3072.).round(7).tolist(),
                      "loss": p[:, j, 4:].mean(axis=0).round(7).tolist()}
                      for j, n in enumerate(N)}}
    gain = ((scores["A"][:, :, 0]-scores["A"][:, :, 1])+
            (scores["B"][:, :, 1]-scores["B"][:, :, 0]))/2
    out["G"] = {str(n): interval(gain[:, j]) for j, n in enumerate(N)}
    change = gain[:, 1]-gain[:, -1]
    out["drop"] = interval(change)
    out["drop_ge_0.20"] = int((change >= .2).sum())
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data", nargs="?", type=Path, default=Path(__file__).with_name("blocks.jsonl"))
    path = ap.parse_args().data
    rows = [json.loads(s) for s in path.read_text(encoding="ascii").splitlines()]
    assert len(rows) == 128
    by_seed = {(b["seed"], b["width"]): b["styles"] for b in rows}
    for seed in range(290001, 290065):
        assert by_seed[seed, 64] == by_seed[seed, 512]
    samples = np.random.Generator(np.random.PCG64(15551)).integers(0, 64, (10000, 64))
    result = {w: summarize(rows, w, samples) for w in (64, 512)}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
