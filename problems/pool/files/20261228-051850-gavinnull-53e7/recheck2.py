"""Second re-check for legacy-fda95f8a38c8 with cases NOT taken from the
original record (seeded random circuits and points, exact rationals, stdlib).

C1  200 random circuits, 2-6 parts, integer jumps in [-20, 20] (0 with
    probability 1/2), reduced lengths p/q (p 1..30, q 1..9).  From p.148,
    u(y) = S*y - O(y) with S = A/L.  Check: part drop = S*lam - jump; loop sum
    of drops = 0; drop == S*lam exactly for parts with jump 0; count parts
    with jump != 0 where drop != S*lam.
C2  200000 random (i, r), i, r = p/q with q 1..1000, values in (0, 50]:
    relative error of Q(i)Q(r) vs i*r <= 3; equality only at i = r = 1/2.
    Plus grids of step 1/7 and 1/3 on (0, 6]^2 (they do not contain 1/2).
C3  Same random points: |ir - Q(i)Q(r)| <= (Q(i)+Q(r))/2 + 1/4; and random
    (i, r1, r2): |i(r1+r2) - Q(i)(Q(r1)+Q(r2))| <= Q(i) + R^/2 + 1/2.
    Report max of error/bound.
Q(x) = floor(x + 1/2) (half up), x >= 0.
"""
import json
import random
from fractions import Fraction as F
from math import floor

rng = random.Random(20261228)


def Q(x):
    return floor(x + F(1, 2))


def rand_frac(hi, qmax):
    q = rng.randint(1, qmax)
    return F(rng.randint(1, hi * q), q)


out = {}

# C1
bad_formula = bad_loop = bad_passive = 0
active_neq = active = passive = 0
for _ in range(200):
    n = rng.randint(2, 6)
    jumps = [0 if rng.random() < 0.5 else rng.randint(-20, 20) for _ in range(n)]
    lams = [F(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(n)]
    A, L = sum(jumps), sum(lams)
    S = F(A) / L

    def u(y, o):
        return S * y - o

    y = F(0)
    o = 0
    drops = []
    for j, lam in zip(jumps, lams):
        u0 = u(y, o)          # just before the jump at the start of the part
        o += j
        y += lam
        drops.append(u(y, o) - u0)
    bad_loop += sum(drops) != 0
    for j, lam, d in zip(jumps, lams, drops):
        bad_formula += d != S * lam - j
        if j == 0:
            passive += 1
            bad_passive += d != S * lam
        else:
            active += 1
            active_neq += d != S * lam
out['C1'] = {'circuits': 200, 'formula_violations': bad_formula,
             'loop_sum_nonzero': bad_loop, 'passive_parts': passive,
             'passive_mismatch': bad_passive, 'active_parts': active,
             'active_drop_ne_S_lambda': active_neq}

# C2 / C3 single
worst_rel, arg_rel, eq3 = F(0), None, []
worst_ratio1 = F(0)
viol_rel = viol1 = 0
pts = [(rand_frac(50, 1000), rand_frac(50, 1000)) for _ in range(200000)]
pts.append((F(1, 2), F(1, 2)))
for i, r in pts:
    t = i * r
    p = Q(i) * Q(r)
    e = abs(p - t) / t
    viol_rel += e > 3
    if e == 3:
        eq3.append((str(i), str(r)))
    if e > worst_rel:
        worst_rel, arg_rel = e, (str(i), str(r))
    b = F(Q(i) + Q(r), 2) + F(1, 4)
    viol1 += abs(t - p) > b
    worst_ratio1 = max(worst_ratio1, abs(t - p) / b)
grid = {}
for step in (7, 3):
    w = F(0)
    for a in range(1, 6 * step + 1):
        for c in range(1, 6 * step + 1):
            i, r = F(a, step), F(c, step)
            w = max(w, abs(Q(i) * Q(r) - i * r) / (i * r))
    grid['step_1/%d' % step] = str(w)
out['C2'] = {'random_points': len(pts) - 1, 'violations_gt_3': viol_rel,
             'max_rel': str(worst_rel), 'argmax': arg_rel,
             'points_with_rel_eq_3': eq3[:5], 'grid_max_rel': grid}

# C3 series
viol2 = 0
worst_ratio2 = F(0)
for _ in range(100000):
    i, r1, r2 = rand_frac(30, 1000), rand_frac(30, 1000), rand_frac(30, 1000)
    Rh = Q(r1) + Q(r2)
    e = abs(i * (r1 + r2) - Q(i) * Rh)
    b = Q(i) + F(Rh, 2) + F(1, 2)
    viol2 += e > b
    worst_ratio2 = max(worst_ratio2, e / b)
out['C3'] = {'single_violations': viol1,
             'single_max_err_over_bound': float(worst_ratio1),
             'series_triples': 100000, 'series_violations': viol2,
             'series_max_err_over_bound': float(worst_ratio2)}

print(json.dumps(out, sort_keys=True, indent=1))
