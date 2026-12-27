#!/usr/bin/env python3
"""Count molecules by hydrogen-bond type (donors, acceptors) with the criterion of water.bonds.

  types.py TOOLS_DIR FILE.xyz ...
"""
import sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import water

keys = ["DDAA", "DDA", "DAA", "DA", "DDAAA", "other"]
print("file\tE\thbonds\t" + "\t".join(keys))
for path in sys.argv[2:]:
    model, mols = next(water.read(path))
    e = [w[2:] for w in Path(path).read_text(encoding="utf-8").splitlines()[1].split() if w.startswith("E=")]
    b = water.bonds(mols)
    don, acc = Counter(i for i, _ in b), Counter(j for _, j in b)
    c = Counter()
    for i in range(len(mols)):
        k = "D" * don[i] + "A" * acc[i]
        c[k if k in keys else "other"] += 1
    print(f"{Path(path).name}\t{e[0] if e else ''}\t{len(b)}\t" + "\t".join(str(c[k]) for k in keys))
