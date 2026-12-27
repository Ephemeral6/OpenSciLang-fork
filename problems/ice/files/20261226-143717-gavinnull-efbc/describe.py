#!/usr/bin/env python3
"""Describe MB-pol structures and compare each with the structure it was relaxed from.

  describe.py TOOLS_DIR PAIRS.tsv      PAIRS.tsv: one line per structure, "relaxed.xyz<TAB>source.xyz"

Prints, for each relaxed structure: n, MB-pol energy from the comment line, CHILL+ core (water.ice), hydrogen bonds
(water.bonds), closest O-O distance, whether the O atoms form one cluster (O-O < 4 A), and, after optimal superposition
of the O atoms with the same numbering (Kabsch), the median and largest O displacement relative to the source and the
number of O moving more than 1 A.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[1])
import water


def load(path):
    model, mols = next(water.read(path))
    e = [w[2:] for w in Path(path).read_text(encoding="utf-8").splitlines()[1].split() if w.startswith("E=")]
    return mols, float(e[0]) if e else float("nan")


def kabsch(a, b):
    a, b = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return np.linalg.norm(a @ r - b, axis=1)


print("relaxed\tn\tE_mbpol\tcore\thbonds\tminOO\tconnected\tmedian_dO\tmax_dO\tn_dO>1A")
for line in Path(sys.argv[2]).read_text().split("\n"):
    if not line.strip():
        continue
    rel, src = line.split("\t")
    mols, e = load(rel)
    o = np.array([m[0] for m in mols])
    d = np.linalg.norm(o[:, None] - o[None], axis=2)
    np.fill_diagonal(d, 9)
    seen, todo = {0}, [0]
    while todo:
        a = todo.pop()
        for b in np.nonzero(d[a] < 4)[0]:
            if int(b) not in seen:
                seen.add(int(b)); todo.append(int(b))
    so = np.array([m[0] for m in next(water.read(src))[1]])
    disp = kabsch(so, o)
    print(f"{Path(rel).name}\t{len(mols)}\t{e:.4f}\t{len(water.ice(mols)[1])}\t{len(water.bonds(mols))}\t{d.min():.3f}\t{len(seen) == len(mols)}\t"
          f"{np.median(disp):.3f}\t{disp.max():.3f}\t{int((disp > 1).sum())}")
