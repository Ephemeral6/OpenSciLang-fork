# Independent exact recomputation for legacy-87ea9cb034be (pure Python, no third-party code).
from fractions import Fraction as F
from math import comb

# Toy population as specified in the record: kappa_i = i/20, c/a_i = 9/10 - (4/5) kappa_i, i = 1..19
pop = [(F(i, 20), F(9, 10) - F(4, 5) * F(i, 20)) for i in range(1, 20)]

def med(xs):
    xs = sorted(xs); n = len(xs)
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2

def gap(sample, lo, hi):
    high = [c for k, c in sample if k > hi]
    low = [c for k, c in sample if k < lo]
    return len(high), len(low), med(low) - med(high)

def show(tag, r):
    print(f"{tag}: n_high={r[0]} n_low={r[1]} gap={r[2]}")
    return r[2]

print("A. same population, thresholds only")
a1 = show(" (0.3,0.4)", gap(pop, F(3, 10), F(2, 5)))
a0 = show(" (0.7,0.9)", gap(pop, F(7, 10), F(9, 10)))
print(" change:", a0 - a1)

print("B. monotone relabel kappa'=(1+kappa)/2")
shift = [((1 + k) / 2, c) for k, c in pop]
b1 = show(" fixed (0.7,0.9), original", gap(pop, F(7, 10), F(9, 10)))
b0 = show(" fixed (0.7,0.9), relabelled", gap(shift, F(7, 10), F(9, 10)))
print(" change:", b0 - b1)
# rank-matched: select the same ranks in both epochs (top 7 / bottom 6, as tertile-like cut)
def rank_gap(sample, n_low, n_high):
    s = sorted(sample)
    return n_high, n_low, med([c for _, c in s[:n_low]]) - med([c for _, c in s[-n_high:]])
r1 = show(" rank-matched (bottom 6, top 7), original", rank_gap(pop, 6, 7))
r0 = show(" rank-matched (bottom 6, top 7), relabelled", rank_gap(shift, 6, 7))
print(" change:", r0 - r1)
# controls: any strictly increasing map leaves rank-matched gap unchanged; a non-monotone map need not
for name, f in [("kappa^3", lambda k: k**3), ("1-kappa (decreasing, negative control)", lambda k: 1 - k)]:
    print(f" {name}: rank-matched change =", rank_gap([(f(k), c) for k, c in pop], 6, 7)[2] - r1)

print("C. exact two-sample KS, n=m, P(D >= 3/5) by lattice-path counting")
def ks_p(n, h):  # P(max|i-j| >= h) for a uniformly random path from (0,0) to (n,n)
    row = [1] + [0] * n
    for i in range(n + 1):
        new = [0] * (n + 1)
        for j in range(n + 1):
            if abs(i - j) >= h: continue
            if i == 0 and j == 0: new[j] = 1; continue
            new[j] = (row[j] if i > 0 else 0) + (new[j - 1] if j > 0 else 0)
        row = new
    return 1 - F(row[n], comb(2 * n, n))
def ks_D(a, b):
    pts = sorted(set(a) | set(b))
    return max(abs(F(sum(x <= t for x in a), len(a)) - F(sum(x <= t for x in b), len(b))) for t in pts)
for r in (1, 2, 4, 7):
    n = 5 * r
    a = [F(k, 8 * r) for k in range(n)]
    b = [x + F(6 * r - 1, 16 * r) for x in a]
    assert len(set(a) | set(b)) == 2 * n
    D = ks_D(a, b)
    p = ks_p(n, 3 * r)
    print(f" n={n:2d} D={D} p={float(p):.6f} ({float(p):.6e})")
