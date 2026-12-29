"""(1) Window tau of the LJ-optimal HCP: in-plane / inter-layer neighbour ratio - 1.
(2) Distance counts inside the first shells of FCC (cuboctahedron Q_co) and ideal
    HCP (twisted cuboctahedron Q_tco), exact rational arithmetic on squared distances.
(3) Common-neighbour count of every centre bond inside these shells (control: 4)."""
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
getcontext().prec = 40
# c/a of the LJ-optimal HCP, record 20261226-115921-gavinnull-7203 (interval, 30 digits)
ca_lo = Decimal("1.632763304937708637961450413920")
ca_hi = Decimal("1.632763304937708637961450413921")
for ca in (ca_lo, ca_hi):
    ratio2 = Decimal(1) / 3 + ca * ca / 4          # (interlayer / inplane)^2
    tau = 1 / ratio2.sqrt() - 1                    # inplane / interlayer - 1
    print("c/a=%s  b/a=%s  tau=a/b-1=%s" % (ca, ratio2.sqrt(), tau))


def d2(u, v):
    # integer coordinates (X, Y, Z) stand for x = X/2, y = Y*sqrt3/6, z = Z*sqrt(6)/3
    dx = F(u[0] - v[0], 2)
    return dx * dx + F((u[1] - v[1]) ** 2 * 3, 36) + F((u[2] - v[2]) ** 2 * 6, 9)


layer = [(2, 0, 0), (1, 3, 0), (-1, 3, 0), (-2, 0, 0), (-1, -3, 0), (1, -3, 0)]
up = [(1, 1, 1), (-1, 1, 1), (0, -2, 1)]
hcp = layer + up + [(1, 1, -1), (-1, 1, -1), (0, -2, -1)]       # mirror image below
fcc = layer + up + [(0, 2, -1), (1, -1, -1), (-1, -1, -1)]      # rotated by 60 deg below
for name, S in (("cuboctahedron (FCC)", fcc), ("twisted cuboctahedron (HCP)", hcp)):
    assert all(d2(v, (0, 0, 0)) == 1 for v in S)
    cnt = Counter(d2(u, v) for u, v in combinations(S, 2))
    print(name, "unordered pair counts by squared distance:", sorted(cnt.items()))
    com = [sum(1 for w in S if w != v and d2(w, v) == 1) for v in S]
    print("   common neighbours of each centre bond:", com)
