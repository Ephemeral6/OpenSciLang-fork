"""Supplementary sensitivity to display precision. Run from the attachment directory.

    python precision.py > precision.jsonl
Compare the unrounded signed margins to blocks.jsonl. Only numeric scores are rounded.
"""
import json
import sys
from itertools import combinations
from pathlib import Path

from twins import design, train, normalized, ridge, HISTORIES, WIDTHS, np

GRID = (0., 1.e-10, 1.e-5, 1.e-4, 1.e-3, 2.e-3, 1.e-2)


def test(h, labels, demo, held):
    h = normalized(h)
    truth = labels[demo, 0]
    a = labels[held, 0]
    out = []
    for c in (0., 2.):
        v = ridge(np.column_stack((h[demo], c * truth)), truth)
        s = h[held] @ v[:-1]
        signs = [np.sign(s if u == 0 else np.rint(s/u)) for u in GRID]
        # On conflicts B = -A. Ties count half for each side.
        out.append({"difference": [int(np.dot(q, a)) for q in signs],
                    "ties": [int((q == 0).sum()) for q in signs],
                    "max_abs": float(np.max(np.abs(s))),
                    "signed": float(s @ a / len(a))})
    return out


def rerun(seed, width, original):
    styles, x, r, batches, demo, fit, held = design(seed)
    held = held[r[held, 0] != r[held, 1]]
    assert len(held) == 3072 and styles.tolist() == original["styles"]
    a, b, c, d = r.T
    targets = (np.stack((a, c), 1), np.stack((-a, c), 1), np.stack((b, c), 1),
               x[:, :2], x[:, 2:4], np.stack((d, c), 1))
    rng = np.random.Generator(np.random.PCG64([seed, width, 28]))
    initial = rng.normal(0, np.sqrt(2/14), (14, width))
    data = {}
    for history, y in zip(HISTORIES, targets):
        if history == "-A":
            data[history] = data["A"]  # exact weight identity checked by twins.py
            continue
        w = train(x, y, batches, initial)[0]
        data[history] = test(np.maximum(x @ w, 0.), r, demo, held)
    data["random"] = test(np.maximum(x @ initial, 0.), r, demo, held)
    data["raw"] = test(x, r, demo, held)
    i, j = np.asarray(list(combinations(range(14), 2))).T
    data["pairs"] = test(x[:, i] * x[:, j], r, demo, held)
    for name, (_, run) in data.items():
        previous = original["runs"][name]["erase_margin"]
        if abs(run["signed"] - previous) > 1.e-9:
            raise ArithmeticError("rerun signed margin differs")
    return {"seed": seed, "width": width, "runs": data}


def summarize(rows):
    for w in WIDTHS:
        blocks = [b["runs"] for b in rows if b["width"] == w]
        assert len(blocks) == 64
        for history in blocks[0]:
            for j, mode in enumerate(("no_color", "erased")):
                scores = np.array([b[history][j]["difference"] for b in blocks])/3072.
                ties = np.array([b[history][j]["ties"] for b in blocks])
                out = {"width": w, "history": history, "mode": mode,
                       "max_abs": max(b[history][j]["max_abs"] for b in blocks),
                       "ties": ties.sum(axis=0).tolist()}
                for cut in (.10, .90):
                    out[str(cut)] = np.stack([(scores >= cut).sum(axis=0),
                                              (scores <= -cut).sum(axis=0),
                                              (np.abs(scores) < cut).sum(axis=0)], axis=1).tolist()
                print(json.dumps(out))


if __name__ == "__main__":
    if "--summary" in sys.argv:
        summarize([json.loads(line) for line in Path(__file__).with_name(
            "precision.jsonl").read_text(encoding="ascii").splitlines()])
    else:
        lines = Path(__file__).with_name("blocks.jsonl").read_text(encoding="ascii").splitlines()
        assert len(lines) == 128
        for line in lines:
            b = json.loads(line)
            print(json.dumps(rerun(b["seed"], b["width"], b), separators=(",", ":")),
                  flush=True)
