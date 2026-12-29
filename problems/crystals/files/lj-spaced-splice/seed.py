"""Prepare direction seeds from two existing CC BY 4.0 inputs, only for a numerical search."""
from pathlib import Path
from math import ceil
from fractions import Fraction as F
import json
import argparse

import numpy as np


def schedule(root, ratio, steps, delta):
    d = root / "problems/crystals/files"
    c = json.loads((d / "20261227-031208-gavinnull-13c8/cert-R36.json").read_text(encoding="utf-8"))
    z = F(c["lam"]) / (1 - F(29999, 10**12))
    scale = F(".999956829463")
    h = F(c["h"])
    first = F("36.1")
    upper = first + (steps-1)*delta
    # Each row refers to a block in the source file. Choose a prefix of that block.
    rows = [(F(c["radii"][0])*scale, F(c["radii"][1])*scale, 14)]
    for b, u in zip(c["ramp_ends"], c["ramp_coef"]):
        b, u = F(b), F(u)
        rows.append(((b-h)*scale, b*scale, ceil(z*u*(2*b-h))))
    S = sum(ratio**j for j in range(steps))
    t = F("35.99")
    while t < upper:
        g = S/(S-1) if t+h > first else 1
        count = ceil(g*z*F(c["D"])*((t+h)**3-t**3)/(3*scale**3))
        rows.append((t, t+h, count))
        t += h
    return rows


def initial(root, rows, cutoff):
    data = root / "problems/crystals/files/20261229-084732-gavinnull-fae4/pts-a0784.npz"
    with np.load(data, allow_pickle=False) as f:
        x, y = (f[k].astype(float)/2**24 for k in ("X", "Y"))
        poles, old = f["pole"], f["count"]
    a = x*x + y*y
    unit = np.stack([2*x, 2*y, poles*(1-a)], axis=1) / (1+a[:, None])
    selected = [p for p in rows if p[0] < cutoff]
    assert selected == rows[:len(selected)] and len(old) >= len(selected)
    start = np.cumsum(old) - old
    chunks = []
    for i, (l, r, n) in enumerate(selected):
        assert 0 < n <= old[i]
        block = np.empty((n, 5))
        block[:, :2] = [float(l), float(r)]
        block[:, 2:] = unit[start[i]:start[i]+n]
        chunks.append(block)
    return np.concatenate(chunks)

def split_slots(root, ratio, steps, delta, high):
    rows = schedule(root, ratio, steps, delta)
    data = initial(root, rows, F(50))
    original = [n for _, _, n in rows]
    edge = np.cumsum([0]+original)
    state = []
    for i, (lo, hi, nn) in enumerate(rows):
        if lo >= high:
            break
        block = data[edge[i]:edge[i+1]].copy()
        if i != 0:
            power = 2 if i <= 1664 else 3
            t = np.linspace(float(lo)**power, float(hi)**power, nn+1)**(1/power)
            # The exact certificate encloses true breakpoints using integer arithmetic.
            block[:, 0] = t[:-1] - 2e-12
            block[:, 1] = t[1:] + 2e-12
        state.append(block)
    allrows = np.concatenate(state)
    return allrows[np.argsort(allrows[:, 0], kind="stable")]


def reduce_inner(root, rows, end=5, width=6):
    j = root / "problems/crystals/files/20261227-031208-gavinnull-13c8/cert-R36.json"
    c = json.loads(j.read_text(encoding="utf-8"))
    z = F(c["lam"]) / (1 - F(29999, 10**12))
    h = F(c["h"])
    mass = [z*F(u)*(2*F(b)-h) for b,u in zip(c["ramp_ends"],c["ramp_coef"])]
    runs = []
    for i in range(len(mass)):
        l, r, _ = rows[i+1]
        if r > end:
            break
        if runs and len(runs[-1]) < width and rows[runs[-1][-1]+1][1] == l:
            runs[-1].append(i)
        else:
            runs.append([i])
    return runs, mass


def prepared(root, ratio=F(5,4), steps=12, delta=F(9,10), end=5, width=6,
             cutoff=50, source=None):
    rows = schedule(root, ratio, steps, delta)
    data = initial(root, rows, F(50)) if source is None else source
    runs, mass = reduce_inner(root, rows, end, width)
    offsets = np.cumsum([0]+[k for _, _, k in rows])
    out = [data[:14]]
    for g in runs:
        # Track the original point index ranges as well as the mass function.
        total = sum(mass[i] for i in g)
        n = ceil(total)
        edges = np.linspace(0, float(total), n+1)
        carry = np.cumsum([0]+[float(mass[i]) for i in g])
        edge2 = np.array([float(rows[g[0]+1][0])**2]+[float(rows[i+1][1])**2 for i in g])
        t = np.sqrt(np.interp(edges,carry,edge2))
        old = [rows[i+1][2] for i in g]
        counts = [int(mass[i]) for i in g]
        for k in sorted(range(len(g)), key=lambda p: counts[p]-mass[g[p]])[:n-sum(counts)]:
            counts[k] += 1
        assert sum(counts)==n and all(a<=b for a,b in zip(counts,old))
        block = np.concatenate([data[offsets[i+1]:offsets[i+1]+ct] for i,ct in zip(g,counts)])
        block[:,0] = t[:-1]-2e-12
        block[:,1] = t[1:]+2e-12
        out.append(block)
    for i in range(2+runs[-1][-1], len(rows)):
        lo,hi,nn = rows[i]
        if lo >= cutoff:
            break
        block=data[offsets[i]:offsets[i+1]].copy()
        power = 2 if i <= 1664 else 3
        t = np.linspace(float(lo)**power, float(hi)**power, nn+1)**(1/power)
        block[:,0] = t[:-1]-2e-12
        block[:,1] = t[1:]+2e-12
        out.append(block)
    result = np.concatenate(out)
    return result[np.argsort(result[:,0],kind="stable")]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file", type=Path)
    ap.add_argument("--root", type=Path, default=Path("."))
    ap.add_argument("--width", type=int, default=6, help="0 unsplit, 1 single quantiles, 2+ grouped")
    arg = ap.parse_args()
    if arg.width == 0:
        seed = initial(arg.root,schedule(arg.root,F(5,4),12,F(9,10)),50)
    elif arg.width == 1:
        seed = split_slots(arg.root,F(5,4),12,F(9,10),50)
    else:
        seed = prepared(arg.root,width=arg.width)
    seed.astype("<f8").tofile(arg.file)
    print(len(seed),"directions")
