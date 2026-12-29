"""Controls for the box bound (floating point comparisons, single process).
1. Point bounds at FCC / 9R against the independent float model (lay.py, P = 30) and literature values.
2. Random boxes: the certified lower bound must not exceed the float energy at random points of the box.
3. Negative control: a box around 9R must not certify a target above E(9R).
"""
import numpy as np, sys
from cert5 import Setup, box_lower
from bb import family, SITE, T1, T2
import lay

st = Setup(P=16.0)
rng = np.random.default_rng(1)

def to9(slice_, q):
    X2 = SITE[slice_[0]]; C = SITE[slice_[1]]
    u = np.array(q[:2])
    f1 = u; f2 = np.array([X2, X2]) - u; f3 = np.array([C, C]) - np.array([X2, X2])
    return np.array([f1[0], f1[1], q[2], f2[0], f2[1], q[3], f3[0], f3[1], q[4]])

print("1. point bounds (lower bound <= float model value)")
for name, sl, u in (("9R", "AB", (1 / 3, 1 / 3)), ("9R'", "AB", (2 / 3, 2 / 3)), ("FCC", "CA", (1 / 3, 1 / 3))):
    par = family(SITE[sl[0]], SITE[sl[1]])
    q = np.array([u[0], u[1], 0.8164965809, 0.8164965809, 0.8164965809])
    lb, info = box_lower(st, par, q, np.zeros(5))
    ef = lay.estar(to9(sl, q), P=30.0)
    print(f"  {name}: lb = {lb:.9f}  float = {ef:.9f}  diff = {ef - lb:.2e}")

print("2. random boxes")
worst = np.inf; nb = 0
for sl in ("AB", "BA", "BC", "AA", "BB"):
    par = family(SITE[sl[0]], SITE[sl[1]])
    for t in range(6):
        c = np.array([rng.uniform(-0.3, 0.3), rng.uniform(0, 0.6), *rng.uniform(0.7, 1.1, 3)])
        h = np.array([*rng.uniform(0.002, 0.02, 2), *rng.uniform(0.002, 0.02, 3)])
        c = np.round(c * 2 ** 20) / 2 ** 20; h = np.round(h * 2 ** 20) / 2 ** 20
        lb, info = box_lower(st, par, c, h)
        es = [lay.estar(to9(sl, c + h * rng.uniform(-1, 1, 5)), P=20.0) for _ in range(25)]
        es += [lay.estar(to9(sl, c + h * rng.choice([-1, 1], 5)), P=20.0) for _ in range(15)]
        gap = min(es) - lb; worst = min(worst, gap); nb += 1
        print(f"  {sl} box {t}: lb = {lb:.6f}  min sampled = {min(es):.6f}  gap = {gap:.2e}", flush=True)
print(f"  {nb} boxes, smallest gap (sampled min - bound) = {worst:.2e}  (must be > 0)")

print("3. negative control: box of half-width 1e-4 around 9R; target above E(9R)")
par = family(SITE["A"], SITE["B"])
q = np.array([1 / 3, 1 / 3, 0.8164965809, 0.8164965809, 0.8164965809])
q = np.round(q * 2 ** 30) / 2 ** 30
lb, info = box_lower(st, par, q, np.full(5, 1e-4))
print(f"  lb = {lb:.9f}; certifies -8.6107 ? {lb > -8.6107} (must be False); certifies T1 ? {lb > T1}")
