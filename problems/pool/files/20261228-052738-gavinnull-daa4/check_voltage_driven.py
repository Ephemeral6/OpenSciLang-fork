"""Independent exhaustive check of sum-first vs distribute-first series drops.

Domain: eps, r1, r2 in 0..255, R = r1 + r2 > 0 (natural-number arithmetic).
  sum-first:        v_k = (eps // R) * r_k
  distribute-first: d_k = (eps * r_k) // R
Reports: domain size, share of inputs with v_1 == d_1 and v_2 == d_2,
violations of 0 <= d_k - v_k <= max(r_k - 1, 0), tightness of the bound,
the OpenStax Example 10.2 case, and the Example 10.1 internal-resistance ratio.
"""
import numpy as np

r1, r2 = np.meshgrid(np.arange(256, dtype=np.int64), np.arange(256, dtype=np.int64), indexing="ij")
r1 = r1.ravel(); r2 = r2.ravel()
R = r1 + r2
keep = R > 0
r1, r2, R = r1[keep], r2[keep], R[keep]

total = 0
both_equal = 0
viol = 0
max_gap_hits = 0  # inputs where d_k - v_k == r_k - 1 for some k with r_k >= 2
max_diff = 0
for eps in range(256):
    q = eps // R
    ok = np.ones(R.shape, dtype=bool)
    for rk in (r1, r2):
        v = q * rk
        d = (eps * rk) // R
        diff = d - v
        bound = np.maximum(rk - 1, 0)
        viol += int(np.count_nonzero((diff < 0) | (diff > bound)))
        ok &= (diff == 0)
        max_diff = max(max_diff, int(diff.max()))
        max_gap_hits += int(np.count_nonzero((rk >= 2) & (diff == rk - 1)))
    total += R.size
    both_equal += int(np.count_nonzero(ok))

print("domain size", total)
print("both drops equal", both_equal, "share %.6f%%" % (100.0 * both_equal / total))
print("bound violations", viol)
print("max d-v", max_diff, "; (input,k) pairs attaining r_k-1 with r_k>=2:", max_gap_hits)

# Secondary counts (added after the blind pass, to compare with the record's artifact)
eq_nd = eq_nd_r0 = cond_bad = div_bad = maxdiff_ties = sf_max = sf_ties = i0_pos = 0
hist = {}
for eps in range(256):
    q = eps // R; s = eps % R
    v1, v2 = q * r1, q * r2
    d1, d2 = (eps * r1) // R, (eps * r2) // R
    same = (v1 == d1) & (v2 == d2)
    eq_nd += int(np.count_nonzero(same & (s > 0)))
    eq_nd_r0 += int(np.count_nonzero(same & (s > 0) & ((r1 == 0) | (r2 == 0))))
    cond_bad += int(np.count_nonzero(same != ((s * r1 < R) & (s * r2 < R))))
    div_bad += int(np.count_nonzero((s == 0) & ~same))
    maxdiff_ties += int(np.count_nonzero(d1 - v1 == 254) + np.count_nonzero(d2 - v2 == 254))
    c = eps - (v1 + v2)
    m = int(c.max())
    if m > sf_max:
        sf_max, sf_ties = m, 0
    if m == sf_max:
        sf_ties += int(np.count_nonzero(c == m))
    for val, cnt in zip(*np.unique(eps - (d1 + d2), return_counts=True)):
        hist[int(val)] = hist.get(int(val), 0) + int(cnt)
    i0_pos += int(np.count_nonzero((q == 0) & (d1 + d2 >= 1)))
print("equal but R does not divide eps", eq_nd, "of which with some r_k=0", eq_nd_r0)
print("mismatches of 'equal iff s*r1<R and s*r2<R'", cond_bad, "; divisible but unequal", div_bad)
print("(input,k) pairs with d-v=254", maxdiff_ties)
print("sum-first deficit eps-(v1+v2): max", sf_max, "ties", sf_ties)
print("distribute-first deficit histogram", hist)
print("I=0 but d1+d2>=1", i0_pos)

# Draft current_floor(v: u16, r1: u8, r2: u8) -> u16 fed into an u8 current port:
# v in 0..65535, L = r1 + r2 in 1..510, count (v, L) with v // L > 255
L = np.arange(1, 511, dtype=np.int64)
over = int(np.maximum(65536 - 256 * L, 0).sum())  # v // L > 255  <=>  v >= 256 L
brute = sum(int(np.count_nonzero(np.arange(65536) // l > 255)) for l in range(1, 511))
print("current_floor pairs", 65536 * 510, "overflow closed form", over, "brute", brute,
      "256//1 mod 256 =", (256 // 1) % 256, "300//1 mod 256 =", (300 // 1) % 256)

# OpenStax UP2 Example 10.2: 9 V, R1..R4 = 20 ohm, R5 = 10 ohm
rs = [20, 20, 20, 20, 10]; E = 9; Rt = sum(rs)
print("Ex10.2 Rt", Rt, "I_floor", E // Rt, "sum-first", [(E // Rt) * r for r in rs],
      "distribute-first", [(E * r) // Rt for r in rs], "sum", sum((E * r) // Rt for r in rs))
# OpenStax UP2 Example 10.1: 12.0 V, r = 0.100 ohm, load 0.500 ohm
I_with = 12.0 / (0.5 + 0.1); I_without = 12.0 / 0.5
print("Ex10.1 I_with %.3f A, I_without %.3f A, overestimate %.3f%%" % (I_with, I_without, 100 * (I_without / I_with - 1)))
