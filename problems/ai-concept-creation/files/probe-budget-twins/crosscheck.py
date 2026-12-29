"""Cross-check one block using a separate MLP, Adam and QR implementation.

    python crosscheck.py

Requires PyTorch for CPU, in addition to NumPy. No downloaded weights.
"""
import json
from pathlib import Path

from twins import design, train, normalized, ridge, LAM, np
import torch
from torch import nn

torch.set_num_threads(1)
torch.set_default_dtype(torch.float64)


def independent(old, labels, x, batch_index):
    layers = nn.Sequential(nn.Linear(14, old.shape[1], bias=False), nn.ReLU(),
                           nn.Linear(old.shape[1], 2, bias=False))
    with torch.no_grad():
        layers[0].weight.copy_(torch.tensor(old.T))
        layers[2].weight.zero_()
    opt = torch.optim.Adam(layers.parameters(), lr=0.01, foreach=False)
    xt = torch.tensor(x)
    yt = torch.tensor(labels)
    for ix in torch.tensor(batch_index):
        opt.zero_grad(set_to_none=True)
        nn.functional.mse_loss(layers(xt[ix]), yt[ix]).backward()
        opt.step()
    with torch.no_grad():
        return (layers[0].weight.T.clone().numpy(), layers[2].weight.T.clone().numpy(),
                nn.functional.normalize(layers[:2](xt)))


def audit(width, key, original):
    seed = 290001
    styles, x, rules, batch_index, _, fit, test = design(seed)
    assert len(set(map(tuple, x))) == 16384
    assert (x == np.sign(x)).all()
    # Rebuild the two equality tasks without multiplication.
    target = np.where(x[:, (0, 2, 4, 6)] == x[:, (1, 3, 5, 7)], 1., -1.)
    assert np.array_equal(rules, target)
    y = target[:, [{"A": 0, "B": 1, "other": 3}[key], 2]]
    initial = np.random.Generator(np.random.PCG64([seed, width, 28])).normal(
        0, np.sqrt(2/14), (14, width))
    w0, v0 = train(x, y, batch_index, initial)
    w1, v1, h1 = independent(initial, y, x, batch_index)
    h0 = normalized(np.maximum(x @ w0, 0.))
    largest = float(max(np.max(np.abs(w0-w1)), np.max(np.abs(v0-v1))))
    row = {"width": width, "history": key, "max_weight_gap": largest, "probes": []}
    for n, index in ((16, 1), (4096, 5)):
        sub = fit[:n]
        a = torch.cat((h1[sub], (n*LAM)**.5 * torch.eye(width)), dim=0)
        b = torch.cat((torch.tensor(target[sub, :2]), torch.zeros((width, 2))), dim=0)
        u = torch.linalg.lstsq(a, b, driver="gels").solution
        s1 = (h1[test] @ u).numpy()
        s0 = h0[test] @ ridge(h0[sub], rules[sub, :2])
        maximum = float(np.abs(s1-s0).max())
        saved = original[key]["probes"][index]
        k = np.where(s1 >= 0, 1., -1.) == target[test, :2]
        same = target[test, 0] == target[test, 1]
        counts = k[same].sum(axis=0).tolist()+k[~same].sum(axis=0).tolist()
        row["probes"].append({"n": n, "max_score_gap": maximum, "counts": counts,
                              "match": bool(counts == saved[:4] and maximum < 1.e-6)})
    return row


if __name__ == "__main__":
    rows = [json.loads(s) for s in Path(__file__).with_name(
        "blocks.jsonl").read_text(encoding="ascii").splitlines()]
    out = [audit(r["width"], key, r["runs"]) for r in rows if r["seed"] == 290001
           for key in ("A", "B", "other")]
    print(json.dumps({"torch": torch.__version__, "checks": out}, indent=2))
    assert len(out) == 6 and all(p["match"] for row in out for p in row["probes"])
