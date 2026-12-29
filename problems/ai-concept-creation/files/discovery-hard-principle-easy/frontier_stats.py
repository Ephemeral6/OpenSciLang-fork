#!/usr/bin/env python3
"""Exact paired statistics and ratio-deflated Ville martingale e-values for F1/F2 frontier experiments."""

from __future__ import annotations

import json
import math
from itertools import combinations, product
from typing import Dict, List, Tuple


def exact_paired_signflip_p(diffs: List[float]) -> float:
    """Exact two-sided paired sign-flip test (all 2^N sign assignments)."""
    n = len(diffs)
    obs = abs(sum(diffs))
    if obs <= 1e-12:
        return 1.0
    if n <= 16:
        ext = 0
        tot = 1 << n
        for mask in range(tot):
            s = sum(diffs[i] if (mask >> i) & 1 else -diffs[i] for i in range(n))
            if abs(s) >= obs - 1e-12:
                ext += 1
        return ext / tot
    raise ValueError("N > 16 not supported for exact enumeration")


def exact_unpaired_perm_p(xs: List[float], ys: List[float]) -> float:
    pooled = xs + ys
    n = len(xs)
    obs = abs(sum(xs) / n - sum(ys) / len(ys))
    tot = ext = 0
    for idxs in combinations(range(len(pooled)), n):
        s = set(idxs)
        g1 = [pooled[i] for i in idxs]
        g2 = [pooled[i] for i in range(len(pooled)) if i not in s]
        tot += 1
        if abs(sum(g1) / n - sum(g2) / len(g2)) >= obs - 1e-12:
            ext += 1
    return ext / tot


def robust_multiclass_evalue(
    correct_counts: List[int],
    totals: List[int],
    p0: float,
    eps: float = 0.05,
    lam: float = 0.5,
) -> Dict:
    """Ratio-deflated binary-hit martingale e-value against chance baseline p0 (from #1151 / #1269).

    Under miscalibration ratio bound P_0(hit) <= (1 + eps) * p0,
    the per-world betting factor on Bernoulli(b = min(1, (1+eps)*p0)) is:
      E_t = (1 + lam * (x_t - b)) / (1 + ...)?
    More simply, the exact mixture/likelihood-ratio e-value with clipped baseline b = min(0.99, (1+eps)*p0)
    and predictable bet q = max(b, 0.5) (fixed before seeing outcomes!) is:
      M_t = ((q / b) ** c_t) * (((1 - q) / (1 - b)) ** (n_t - c_t))
    Because E_{p <= b}[M_t] <= 1 for every step t, M_T is a valid anytime supermartingale!
    """
    b = min(0.99, (1.0 + eps) * p0)
    # Use predictable betting probability q strictly > b (fixed prior target, e.g., b + lam*(1-b))
    q = min(0.99, b + lam * (1.0 - b))
    log_e = 0.0
    for c, n in zip(correct_counts, totals):
        log_e += c * math.log(q / b) + (n - c) * math.log((1.0 - q) / (1.0 - b))
    e_val = math.exp(min(700.0, log_e))
    return {
        "p0": round(p0, 6),
        "eps": eps,
        "b_deflated": round(b, 6),
        "q_bet": round(q, 6),
        "log10_evalue": round(log_e / math.log(10.0), 4),
        "evalue_capped_1e300": round(e_val, 4) if log_e < 690 else ">1e300",
        "reject_alpha_005": log_e >= math.log(20.0),
    }


def wilson_ci(k: int, n: int, z: float = 1.96) -> Tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return (round(max(0.0, center - half), 4), round(min(1.0, center + half), 4))


if __name__ == "__main__":
    print("frontier_stats module OK")
