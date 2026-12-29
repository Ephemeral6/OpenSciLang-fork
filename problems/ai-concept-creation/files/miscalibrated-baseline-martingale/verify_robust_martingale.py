#!/usr/bin/env python3
"""Robust Martingale under Miscalibrated Baselines (Study 8A).

Directly answers Open Problem #2 of `blind-evaluator-protocol`:
When the evaluator's baseline estimate b_hat can deviate from the true null
probability b* by |b_hat - b*| <= eps:
  1. The naive likelihood-ratio e-value E(q, b_hat, y) has exact null expectation
       E_{b*}[E(q, b_hat, y)] = 1 + (b* - b_hat) * (q - b_hat) / (b_hat * (1 - b_hat))
     which exceeds 1 whenever an adversary cherry-picks questions where the
     evaluator underestimated predictability (b* > b_hat for q > b_hat)!
  2. The eps-deflated robust e-value
       E^(eps)(q, b_hat, y) = [q^y (1-q)^(1-y)] / [min(1, b_hat+eps)^y * min(1, 1-b_hat+eps)^(1-y)]
     satisfies E_{b*}[E^(eps)] <= 1 for EVERY b* in [b_hat-eps, b_hat+eps] and
     every q in (0, 1), preserving Ville's anytime-valid inequality FPR <= alpha!
  3. Quantifies the exact power-cost curve of E^(eps) as eps increases from 0.0
     to 0.36 for genuine skill (p* = 0.85, b_hat = 0.50), pinpointing the
     blindness breakdown threshold b_hat + eps >= p*.

Pure Python standard library only (zero third-party dependencies).
"""

from __future__ import annotations

import json
import math
import random
import sys
from fractions import Fraction
from typing import Dict, List


def exact_naive_expectation(q: Fraction, b_hat: Fraction, b_star: Fraction) -> Fraction:
    """Exact E_{Y ~ Bern(b*)}[ E_naive(q, b_hat, Y) ]."""
    return b_star * (q / b_hat) + (1 - b_star) * ((1 - q) / (1 - b_hat))


def exact_robust_expectation(q: Fraction, b_hat: Fraction, b_star: Fraction, eps: Fraction) -> Fraction:
    """Exact E_{Y ~ Bern(b*)}[ E^(eps)(q, b_hat, Y) ]."""
    denom1 = min(Fraction(1), b_hat + eps)
    denom0 = min(Fraction(1), Fraction(1) - b_hat + eps)
    return b_star * (q / denom1) + (1 - b_star) * ((1 - q) / denom0)


def verify_exact_rational_identities() -> Dict:
    """Exhaustively check both naive drift formula and robust <= 1 guarantee."""
    b_hats = [Fraction(1, 5), Fraction(2, 5), Fraction(1, 2), Fraction(3, 5), Fraction(4, 5)]
    qs = [Fraction(1, 10), Fraction(3, 10), Fraction(1, 2), Fraction(7, 10), Fraction(9, 10)]
    eps_list = [Fraction(0), Fraction(1, 50), Fraction(1, 20), Fraction(1, 10)]

    max_naive_exp = Fraction(0)
    max_robust_exp = Fraction(0)
    checks = 0
    for bh in b_hats:
        for q in qs:
            for eps in eps_list:
                # Check endpoints and midpoint of [bh - eps, bh + eps] clipped to [0, 1]
                lo = max(Fraction(0), bh - eps)
                hi = min(Fraction(1), bh + eps)
                for bs in (lo, bh, hi):
                    e_n = exact_naive_expectation(q, bh, bs)
                    closed = Fraction(1) + (bs - bh) * (q - bh) / (bh * (1 - bh))
                    assert e_n == closed
                    e_r = exact_robust_expectation(q, bh, bs, eps)
                    assert e_r <= Fraction(1)
                    if e_n > max_naive_exp:
                        max_naive_exp = e_n
                    if e_r > max_robust_exp:
                        max_robust_exp = e_r
                    checks += 1

    # Concrete spot check matching claim.json:
    # b_hat=1/2, eps=1/20, q=4/5 -> 1 + (1/20)*(3/10)/(1/4) = 1 + (3/200)*4 = 53/50 = 1.06
    spot = exact_naive_expectation(Fraction(4, 5), Fraction(1, 2), Fraction(11, 20))
    assert spot == Fraction(53, 50)
    spot_rob = exact_robust_expectation(Fraction(4, 5), Fraction(1, 2), Fraction(11, 20), Fraction(1, 20))
    assert spot_rob <= Fraction(1)

    return {
        "rational_grid_checks": checks,
        "max_naive_null_expectation": str(max_naive_exp),
        "max_naive_float": round(float(max_naive_exp), 6),
        "max_robust_null_expectation": str(max_robust_exp),
        "max_robust_float": round(float(max_robust_exp), 6),
        "spot_naive_bh05_eps005_q08": str(spot),
        "spot_robust_bh05_eps005_q08": str(spot_rob),
    }


def step_naive(q: float, bh: float, y: int) -> float:
    return (q / bh) if y == 1 else ((1.0 - q) / (1.0 - bh))


def step_robust(q: float, bh: float, eps: float, y: int) -> float:
    d1 = min(1.0, bh + eps)
    d0 = min(1.0, 1.0 - bh + eps)
    return (q / d1) if y == 1 else ((1.0 - q) / d0)


def simulate_adversarial_cherry_picker(seed: int = 202603) -> Dict:
    """Compare naive vs robust e-value under adversarial eps-underestimation."""
    rng = random.Random(seed)
    n_runs = 4000
    n_steps = 100
    alpha = 0.05
    thresh = 1.0 / alpha  # 20.0
    bh = 0.50

    rows = []
    for eps in (0.0, 0.02, 0.05, 0.08, 0.10, 0.15):
        b_star = bh + eps  # worst-case underestimation
        q_adv = b_star     # optimal adversary matches true b* = bh + eps
        fp_naive = 0
        fp_robust = 0
        for _ in range(n_runs):
            wn = wr = 1.0
            cn = cr = False
            for _t in range(n_steps):
                y = 1 if rng.random() < b_star else 0
                wn *= step_naive(q_adv, bh, y)
                wr *= step_robust(q_adv, bh, eps, y)
                if wn >= thresh:
                    cn = True
                if wr >= thresh:
                    cr = True
            fp_naive += int(cn)
            fp_robust += int(cr)
        fpr_n = fp_naive / n_runs
        fpr_r = fp_robust / n_runs
        assert fpr_r <= 0.055  # Ville anytime bound strictly preserved!
        if eps >= 0.10:
            assert fpr_n > 0.30  # Naive e-value catastrophically broken!
        rows.append({
            "eps": eps,
            "b_star": round(b_star, 4),
            "naive_anytime_fpr": round(fpr_n, 4),
            "robust_anytime_fpr": round(fpr_r, 4),
        })
    return {"n_runs": n_runs, "n_steps": n_steps, "alpha": alpha, "q_adv_rule": "b_hat + eps", "b_hat": bh, "rows": rows}


def simulate_power_cost(seed: int = 202604) -> Dict:
    """Measure genuine-skill detection power (p*=0.85, b_hat=0.50) vs eps inflation."""
    rng = random.Random(seed)
    n_runs = 2000
    n_steps = 50
    thresh = 20.0
    p_true = 0.85
    bh = 0.50
    rows = []
    for eps in (0.0, 0.02, 0.05, 0.08, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40):
        hits = 0
        steps_to_detect = []
        for _ in range(n_runs):
            w = 1.0
            det_step = None
            for t in range(1, n_steps + 1):
                y = 1 if rng.random() < p_true else 0
                w *= step_robust(p_true, bh, eps, y)
                if w >= thresh and det_step is None:
                    det_step = t
            if det_step is not None:
                hits += 1
                steps_to_detect.append(det_step)
        power = hits / n_runs
        if eps >= 0.35:
            assert power == 0.0  # Blindness breakdown: b_hat + eps >= p_true!
        rows.append({
            "eps": eps,
            "effective_null_upper": round(min(1.0, bh + eps), 4),
            "power_within_50_steps": round(power, 4),
            "mean_steps_if_detected": round(sum(steps_to_detect) / len(steps_to_detect), 2) if steps_to_detect else None,
        })
    return {"n_runs": n_runs, "n_steps": n_steps, "p_true": p_true, "b_hat": bh, "breakdown_eps": 0.35, "rows": rows}


def main() -> int:
    report = {
        "exact_rational_identities": verify_exact_rational_identities(),
        "adversarial_cherry_picker_fpr": simulate_adversarial_cherry_picker(),
        "genuine_skill_power_cost": simulate_power_cost(),
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print("ROBUST_MARTINGALE_VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
