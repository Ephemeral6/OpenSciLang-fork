"""Negative/positive controls on the stored integer trial fields of kelvin-x-split.

Perturb one stored integer of one representative chart by +1 (not a sign
flip), re-extend by the record's expand() and count failed seam/triple knot
equations with the record's seams(). Boundary knots should usually fail;
interior knots must not. Run from repository root: python ctrl_field.py INPUT
"""
import json
import random
import sys
from pathlib import Path

X = Path("problems/kelvin-foam/files/kelvin-x-split").resolve()
sys.path.insert(0, str(X))
from fields import expand, seams  # noqa: E402
from model import SIGNS, Input, boundary, v  # noqa: E402

src = Input(Path(sys.argv[1]))
src.verify(Path(sys.argv[1]))
table = json.loads((X / "fields.json").read_text())
rng = random.Random(20261227)
for sig in SIGNS:
    rows = {tuple(map(tuple, k)): list(vals) for k, vals in table[v.label(sig)]}
    base = seams(src.topo, expand(src.topo, sig, rows))
    print(v.label(sig), "unperturbed failures:", base)
    assert base == 0
    keys = sorted(rows)
    stats = {"boundary": [], "interior": [], "corner": []}
    for trial in range(60):
        k = rng.choice(keys)
        kind = ["boundary", "interior", "corner"][trial % 3]
        if kind == "boundary":
            idx = boundary(rng.randrange(4), rng.randrange(1, 20))
        elif kind == "corner":
            idx = boundary(rng.choice((0, 3)), rng.choice((0, 20)))
        else:
            idx = 21 * rng.randrange(1, 20) + rng.randrange(1, 20)
        pert = {kk: list(vv) for kk, vv in rows.items()}
        pert[k][idx] += 1
        try:
            bad = seams(src.topo, expand(src.topo, sig, pert))
        except AssertionError:
            bad = "orbit-inconsistent"
        stats[kind].append(bad)
    for kind, vals in stats.items():
        det = sum(1 for b in vals if b != 0)
        print(f"  +1 at {kind} knot: detected {det}/{len(vals)}  failures {vals}")
    zero = sum(1 for kk in keys if not any(rows[kk]))
    print(f"  representatives: {len(keys)}, identically zero (forced by a signed stabiliser): {zero}")
    # interior knots carry no seam equation; only orbit consistency can reject them
    assert all(b in (0, "orbit-inconsistent") for b in stats["interior"])
print("PASS: interior perturbations never break a seam equation; boundary detections listed above")
