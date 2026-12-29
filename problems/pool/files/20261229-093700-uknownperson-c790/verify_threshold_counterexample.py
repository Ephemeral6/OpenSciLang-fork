"""Independent verification of synthetic threshold-misalignment counterexample
and exact two-sample KS nominal p-values (lattice-path DP, pure Python stdlib).

Target: pool/legacy-87ea9cb034be (Robles et al., arXiv:2601.13431v2 / MNRAS stag147).
"""
from fractions import Fraction as F
import math


def exact_median(values):
    s = sorted(values)
    n = len(s)
    assert n > 0
    if n % 2 == 1:
        return s[n // 2]
    return (s[n // 2 - 1] + s[n // 2]) / 2


def split_bins(sample, lo, hi):
    high = [ca for k, ca in sample if k > hi]
    low = [ca for k, ca in sample if k < lo]
    return high, low


def report_gap(tag, sample, lo, hi):
    high, low = split_bins(sample, lo, hi)
    mh, ml = exact_median(high), exact_median(low)
    gap = ml - mh
    print(
        f"{tag}: low<{lo} (n={len(low)}, med={ml}) | "
        f"high>{hi} (n={len(high)}, med={mh}) | "
        f"gap={gap} ({float(gap):.4f})"
    )
    return gap


def quantile_thresholds(sample, qlo, qhi):
    ks = sorted(k for k, _ in sample)
    n = len(ks)
    return ks[int(qlo * n)], ks[int(qhi * n) - 1]


def max_ks_statistic(a, b):
    """Exact two-sample KS statistic D (as Fraction) for tie-free sorted lists."""
    n, m = len(a), len(b)
    sa, sb = sorted(a), sorted(b)
    assert len(set(sa).union(sb)) == n + m, "Inputs must be tie-free"
    i = j = 0
    d_max = F(0)
    while i < n or j < m:
        if i < n and (j == m or sa[i] < sb[j]):
            i += 1
        else:
            j += 1
        d = abs(F(i, n) - F(j, m))
        if d > d_max:
            d_max = d
    return d_max


def ks_exact_p_equal_n(n, d_frac):
    """Exact two-sided p = P(D_{n,n} >= d_frac) under continuous i.i.d. H0.

    Uses exact integer DP counting lattice paths from (0,0) to (n,n)
    that stay strictly inside |i - j| < d_frac * n.
    """
    total = math.comb(2 * n, n)
    threshold = d_frac * n
    # Path violates if |i - j| >= threshold.
    # So allowed states satisfy abs(i - j) < threshold.
    dp = [0] * (n + 1)
    dp[0] = 1
    for i in range(n + 1):
        new_dp = [0] * (n + 1)
        for j in range(n + 1):
            if F(abs(i - j)) >= threshold:
                new_dp[j] = 0
                continue
            ways = dp[j] if i > 0 else (1 if j == 0 else 0)
            if i > 0 and j > 0:
                ways += new_dp[j - 1]
            elif i == 0 and j > 0:
                ways = new_dp[j - 1]
            new_dp[j] = ways
        dp = new_dp
    strict_inside = dp[n]
    return F(total - strict_inside, total)


def main():
    pop = [(F(i, 20), F(9, 10) - F(4, 5) * F(i, 20)) for i in range(1, 20)]

    print("=== Part 1: Identical population, zero evolution, threshold shift only ===")
    g_z1 = report_gap("z1-like (0.3, 0.4)", pop, F(3, 10), F(2, 5))
    g_z0 = report_gap("z0-like (0.7, 0.9)", pop, F(7, 10), F(9, 10))
    print(f"Gap change (zero evolution): {g_z0 - g_z1} ({float(g_z0 - g_z1):.4f})")
    g_a1 = report_gap("aligned z1 (0.7, 0.9)", pop, F(7, 10), F(9, 10))
    g_a0 = report_gap("aligned z0 (0.7, 0.9)", pop, F(7, 10), F(9, 10))
    print(f"Gap change (aligned):        {g_a0 - g_a1}")

    print("\n=== Part 2: Monotone relabellings and negative control ===")
    pop_lin = [((1 + k) / 2, ca) for k, ca in pop]
    gf_a = report_gap("fixed (0.7,0.9), orig", pop, F(7, 10), F(9, 10))
    gf_b = report_gap("fixed (0.7,0.9), (1+k)/2", pop_lin, F(7, 10), F(9, 10))
    print(f"Gap change (fixed, linear shift): {gf_b - gf_a} ({float(gf_b - gf_a):.4f})")

    lo_a, hi_a = quantile_thresholds(pop, F(1, 3), F(2, 3))
    lo_b, hi_b = quantile_thresholds(pop_lin, F(1, 3), F(2, 3))
    gr_a = report_gap("rank-matched, orig", pop, lo_a, hi_a)
    gr_b = report_gap("rank-matched, (1+k)/2", pop_lin, lo_b, hi_b)
    print(f"Gap change (rank-matched, linear): {gr_b - gr_a}")

    # Positive control: nonlinear strictly monotone shift k'' = k^2
    pop_sq = [(k * k, ca) for k, ca in pop]
    lo_sq, hi_sq = quantile_thresholds(pop_sq, F(1, 3), F(2, 3))
    gr_sq = report_gap("rank-matched, k^2 (pos ctrl)", pop_sq, lo_sq, hi_sq)
    print(f"Gap change (rank-matched, k^2):    {gr_sq - gr_a}")

    # Negative control: order-reversing transform k_rev = 1 - k
    pop_rev = [(1 - k, ca) for k, ca in pop]
    lo_r, hi_r = quantile_thresholds(pop_rev, F(1, 3), F(2, 3))
    gr_rev = report_gap("rank-matched, 1-k (neg ctrl)", pop_rev, lo_r, hi_r)
    print(f"Gap change (rank-matched, 1-k):    {gr_rev - gr_a} ({float(gr_rev - gr_a):.4f})")

    print("\n=== Part 3: Tie-free D=3/5 exact two-sample KS nominal p (lattice-path DP) ===")
    for rep in (1, 2, 4, 7):
        n = 5 * rep
        # Pure integer/Fraction tie-free construction matching D = 3/5
        a = [F(i, 8 * rep) for i in range(n)]
        b = [ai + F(6 * rep - 1, 16 * rep) for ai in a]
        d_val = max_ks_statistic(a, b)
        assert d_val == F(3, 5), f"Got D={d_val}"
        p_exact = ks_exact_p_equal_n(n, d_val)
        print(
            f"n_per_bin={n:2d}  D={d_val} ({float(d_val):.4f})  "
            f"p_exact={float(p_exact):.9e}  (6dp: {float(p_exact):.6f})"
        )


if __name__ == "__main__":
    main()
