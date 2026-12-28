"""Independent check of rounding-error bounds for V = I*R with I, R rounded
half-up to non-negative integers that must fit u8 (I) and u16 (R).
Exact rational arithmetic; analytic sup plus an exhaustive check over the
integer cells near the extremes and a random sweep."""
from fractions import Fraction as F
import math, random

def rnd(x):  # round half up, x >= 0
    return math.floor(x + F(1, 2))

IMAX, RMAX = 255, 65535
# admissible true inputs: rnd(I) <= IMAX  <=>  0 <= I < IMAX + 1/2
half = F(1, 2)

# On a cell I in [n-1/2, n+1/2), R in [m-1/2, m+1/2) (clipped at 0), error
# e = I*R - n*m is bilinear, so extremes lie at cell corners (upper corners
# are excluded points -> supremum, not maximum).
def cell_corners(n, m):
    lo_i, hi_i = max(F(0), n - half), n + half
    lo_r, hi_r = max(F(0), m - half), m + half
    return [(i, r, i * r - n * m, (i, r) == (hi_i, hi_r) or i == hi_i or r == hi_r)
            for i in (lo_i, hi_i) for r in (lo_r, hi_r)]

best_pos = (F(-1), None)   # sup of I*R - V (true above computed)
best_neg = (F(-1), None)   # sup of V - I*R
for n in range(IMAX + 1):
    for m in (0, 1, RMAX - 1, RMAX):
        for i, r, e, open_ in cell_corners(n, m):
            if e > best_pos[0]:
                best_pos = (e, (n, m, i, r, open_))
            if -e > best_neg[0]:
                best_neg = (-e, (n, m, i, r, open_))
# the error is monotone in m for fixed n at the extreme corners, so m in
# {RMAX-1, RMAX} suffices for the max; confirm with a full sweep for n=IMAX
for m in range(RMAX + 1):
    for i, r, e, open_ in cell_corners(IMAX, m):
        assert e <= best_pos[0] and -e <= best_neg[0]

print("sup(IR - V) =", best_pos[0], float(best_pos[0]), "at", best_pos[1])
print("sup(V - IR) =", best_neg[0], float(best_neg[0]), "at", best_neg[1])
analytic = (IMAX + half) * (RMAX + half) - IMAX * RMAX
print("analytic (255.5*65535.5 - 255*65535) =", analytic, float(analytic))

# relative error |V - IR| / (IR) over IR > 0
# V/IR = (n/I)*(m/R); n/I <= 2 with equality at I = 1/2 (n = 1, half-up)
worst = max(F(rnd(i)) / i for i in [F(k, 1000) for k in range(1, 3000)])
print("max rnd(x)/x on grid (0,3) step 1e-3 =", worst, "-> max V/IR =", worst ** 2,
      "rel err =", worst ** 2 - 1)
i = r = half
print("I=R=0.5: V =", rnd(i) * rnd(r), "IR =", i * r,
      "rel err =", (rnd(i) * rnd(r) - i * r) / (i * r))
# negative relative error bounded by 100% (V = 0 when I or R < 1/2)
print("I=0.003 A (3 mA) -> rnd =", rnd(F(3, 1000)))

random.seed(1)
mx = F(0); mrel = F(0)
for _ in range(200000):
    I = F(random.randrange(0, 255500 * 2)) / 2000  # in [0, 255.5)
    R = F(random.randrange(0, 65535500 * 2)) / 2000
    e = abs(I * R - rnd(I) * rnd(R))
    mx = max(mx, e)
    if I * R > 0:
        mrel = max(mrel, e / (I * R))
print("random sweep: max abs =", float(mx), " max rel =", float(mrel))
