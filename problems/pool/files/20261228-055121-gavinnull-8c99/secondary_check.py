"""Brute-force check of the secondary integer numbers in section 2 and 5 of the artifact.

Grid: r1, r2 in 1..255 (ohm), i in 0..255 (A). All arithmetic is exact (int64 / Fraction).
"""
from fractions import Fraction as F
from math import gcd
import numpy as np

r = np.arange(1, 256, dtype=np.int64)
A, B = np.meshgrid(r, r, indexing="ij")
m, s = A * B, A + B

print("floor(Rp)==0 pairs:", int((m // s == 0).sum()))
print("floor(Rp) wrong (non-integer) pairs:", int((m % s != 0).sum()))
g = np.gcd(m, s)
print("max reduced num / den:", int((m // g).max()), int((s // g).max()))
print("bits of max unreduced num / den:", int(m.max()).bit_length(), int(s.max()).bit_length())
ratio = max(F(int(x) ** 2, int(y)) for x, y in zip(s.ravel(), m.ravel()))
print("max series/parallel ratio:", ratio, "; any series==parallel:", bool(((s * s) == m).any()))
print("series >= 4*Rp everywhere:", bool((s * s >= 4 * m).all()),
      "; equality iff r1==r2:", bool((((s * s) == 4 * m) == (A == B)).all()))

diff = 0
best_gap, gap_cnt, gap_ex = -1, 0, []
best_err, err_wit = F(-1), []
wrap = 0
first_diff = first_wrap = None
for i in range(256):
    late = (i * m) // s          # multiply first, then divide
    early = i * (m // s)         # truncate Rp first, then multiply
    d = late - early
    nd = int((d != 0).sum())
    if nd and first_diff is None:
        idx = np.argwhere(d != 0)[0]
        first_diff = (i, int(A[tuple(idx)]), int(B[tuple(idx)]))
    diff += nd
    gmax = int(d.max())
    if gmax > best_gap:
        best_gap, gap_cnt, gap_ex = gmax, 0, []
    if gmax == best_gap:
        sel = np.argwhere(d == gmax)
        gap_cnt += len(sel)
        gap_ex += [(i, int(A[tuple(k)]), int(B[tuple(k)])) for k in sel[:3]]
    # exact error of truncate-first versus exact V = i*m/s: (i*m - early*s)/s
    num = i * m - early * s
    # float preselection, then exact comparison; distinct values differ by >= 1/510**2
    errs = num.astype(np.float64) / s
    cand = np.argwhere(errs >= errs.max() - 1e-9)
    for k in cand:
        e = F(int(num[tuple(k)]), int(s[tuple(k)]))
        if e > best_err:
            best_err, err_wit = e, []
        if e == best_err:
            err_wit.append((i, int(A[tuple(k)]), int(B[tuple(k)])))
    w = i * m > 65535
    nw = int(w.sum())
    if nw and first_wrap is None:
        k = tuple(np.argwhere(w)[0])
        a, b = int(A[k]), int(B[k])
        first_wrap = (i, a, b, F(i * a * b, a + b), ((i * a * b) % 65536) // (a + b))
    wrap += nw
print("truncation-order differing inputs:", diff, "first:", first_diff)
print("max integer gap:", best_gap, "count:", gap_cnt, "examples:", gap_ex[:3])
print("max exact error truncate-first:", best_err, float(best_err), "witnesses:", err_wit)
print("inputs with i*r1*r2 > 65535:", wrap, "first:", first_wrap)
print("max i*r1*r2:", 255 ** 3, (255 ** 3).bit_length(), "bits")
# check 255 A, 16||239 values
print("255A 16||239 late/early:", 255 * 16 * 239 // 255, 255 * (16 * 239 // 255))
