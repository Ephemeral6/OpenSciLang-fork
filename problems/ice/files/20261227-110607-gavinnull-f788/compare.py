"""Compare a relaxed structure with its start: O displacement, O-O network, H-bond donor changes."""
import sys
import numpy as np


def load(path):
    rows = open(path, encoding="utf-8").read().splitlines()
    n = int(rows[0])
    xyz = np.array([[float(v) for v in r.split()[1:4]] for r in rows[2:2 + n]])
    return xyz.reshape(-1, 3, 3)


def hbonds(m, rmax=3.5, cosmax=-np.cos(np.radians(30))):
    """Directed bonds (donor, which H, acceptor) using the water.py rule."""
    o = m[:, 0]
    out = set()
    for i in range(len(m)):
        for h in (1, 2):
            hp = m[i, h]
            d = np.linalg.norm(o - o[i], axis=1)
            for j in np.where((d < rmax) & (d > 0))[0]:
                a, b = o[i] - hp, o[j] - hp
                if a @ b / np.linalg.norm(a) / np.linalg.norm(b) < cosmax:
                    out.add((i, int(j)))
    return out


def oonet(m, r=3.3):
    o = m[:, 0]
    d = np.linalg.norm(o[:, None] - o[None], axis=2)
    return {(i, j) for i in range(len(m)) for j in range(i) if d[i, j] < r}


start = load(sys.argv[1])
for p in sys.argv[2:]:
    m = load(p)
    do = np.linalg.norm(m[:, 0] - start[:, 0], axis=1)
    b0, b1 = hbonds(start), hbonds(m)
    n0, n1 = oonet(start), oonet(m)
    und0 = {tuple(sorted(x)) for x in b0}
    und1 = {tuple(sorted(x)) for x in b1}
    rev = sum(1 for (i, j) in b1 if (j, i) in b0)
    moved = sum(1 for i in range(len(m)) if {x for x in b1 if x[0] == i} != {x for x in b0 if x[0] == i})
    print(f"{p}: O shift max {do.max():.3f} mean {do.mean():.3f} A; O-O(<3.3) edges {len(n0)}->{len(n1)} common {len(n0 & n1)}; "
          f"H-bonds {len(b0)}->{len(b1)}, reversed {rev}, undirected common {len(und0 & und1)}; molecules with changed donor set {moved}")
