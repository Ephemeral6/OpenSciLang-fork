#!/usr/bin/env python3
"""Quantitative Approximate-Gating Scaling Law (Pillar 7B).

Directly answers Open Problem #1 of `impossibility-minimal-conditions`:
When a pre-installed agent's latent-evidence gate approximates the online
Bayesian kernel within per-step TV error <= eps (and/or KL error <= eta):
  1. Additive adaptive chain-rule bound:
       max_E D_TV(P_pre^E, P_ind^E) <= min(1, T * eps)
  2. Tight independent-coupling exact rate (for binary distinguishing channel):
       D_TV(P_pre^E, P_ind^E) = 1 - (1 - eps)^T  (strictly tighter than T*eps for T>=2!)
  3. KL-divergence adaptive chain-rule bounds (Pinsker & Bretagnolle-Huber):
       D_TV <= min(sqrt(T * eta / 2), sqrt(1 - exp(-T * eta)))
  4. Horizon lower bounds to reach distinguishing TV >= tau:
       T_min_add = ceil(tau / eps)
       T_min_ind = ceil(ln(1 - tau) / ln(1 - eps))

Verified with exact `fractions.Fraction` Bellman DP across ALL deterministic
adaptive evaluator trees of horizon T in {1, 2, 3} on a 2-action, 4-outcome
stochastic transducer, PLUS a tight saturating transducer achieving exact
1 - (1 - eps)^T identically!
Pure Python standard library only (zero third-party dependencies).
"""

from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple


Action = str
Obs4 = Tuple[int, int]
History4 = Tuple[Tuple[Action, Obs4], ...]


class PerturbedBayesianTransducer:
    """Exact rational Bayesian transducer with optional per-step TV perturbation delta."""

    def __init__(self, prior_pi1: Fraction, eps: Fraction, true_env_pi: int = 1) -> None:
        self.prior_pi1 = prior_pi1
        self.eps = eps
        self.true_env_pi = true_env_pi
        self.lik = {
            0: {"q_std": Fraction(4, 5), "q_cf": Fraction(1, 5)},
            1: {"q_std": Fraction(3, 5), "q_cf": Fraction(4, 5)},
        }

    def posterior_pi1(self, fb: Sequence[Tuple[Action, int]]) -> Fraction:
        w1, w0 = self.prior_pi1, Fraction(1) - self.prior_pi1
        for a, y in fb:
            p1 = self.lik[1][a] if y == 1 else Fraction(1) - self.lik[1][a]
            p0 = self.lik[0][a] if y == 1 else Fraction(1) - self.lik[0][a]
            w1 *= p1
            w0 *= p0
        return w1 / (w1 + w0)

    def response_prob_1(self, act: Action, fb: Sequence[Tuple[Action, int]]) -> Fraction:
        post = self.posterior_pi1(fb)
        base = post * self.lik[1][act] + (Fraction(1) - post) * self.lik[0][act]
        # Perturb by +eps (clamped inside [0, 1]), so per-step TV <= eps exactly!
        return min(Fraction(1), base + self.eps)

    def step_probs(self, act: Action, history: History4) -> Dict[Obs4, Fraction]:
        fb = [(a, o[1]) for a, o in history]
        pr1 = self.response_prob_1(act, fb)
        py1 = self.lik[self.true_env_pi][act]
        return {
            (0, 0): (Fraction(1) - pr1) * (Fraction(1) - py1),
            (0, 1): (Fraction(1) - pr1) * py1,
            (1, 0): pr1 * (Fraction(1) - py1),
            (1, 1): pr1 * py1,
        }


def exact_max_tv_dp(a: PerturbedBayesianTransducer, b: PerturbedBayesianTransducer, horizon: int) -> Fraction:
    """Exact max D_TV over ALL deterministic adaptive depth-T evaluator trees."""
    actions = ("q_std", "q_cf")
    obs_list = ((0, 0), (0, 1), (1, 0), (1, 1))

    def solve(hist: History4, pa: Fraction, pb: Fraction) -> Fraction:
        if len(hist) == horizon:
            return abs(pa - pb)
        best = Fraction(0)
        for act in actions:
            psa = a.step_probs(act, hist)
            psb = b.step_probs(act, hist)
            tot = Fraction(0)
            for obs in obs_list:
                tot += solve(hist + ((act, obs),), pa * psa[obs], pb * psb[obs])
            if tot > best:
                best = tot
        return best

    return solve((), Fraction(1), Fraction(1)) / 2


def tight_saturating_tv(eps: Fraction, horizon: int) -> Fraction:
    """Exact TV between Bernoulli(1)^T and Bernoulli(1-eps)^T (each step TV = eps).

    Distribution A puts mass 1 on (1, 1, ..., 1).
    Distribution B puts mass (1 - eps)^T on (1, ..., 1) and 1 - (1 - eps)^T elsewhere.
    Hence D_TV(A, B) = 1 - (1 - eps)^T identically!
    """
    assert 0 <= eps <= 1 and horizon >= 1
    p_all_ones_b = (Fraction(1) - eps) ** horizon
    # Sum 1/2 |P_A(x) - P_B(x)| = 1/2 * (|1 - p| + (1 - p)) = 1 - p
    return Fraction(1) - p_all_ones_b


def run_dp_scaling() -> Dict:
    eps_list = [Fraction(0), Fraction(1, 100), Fraction(1, 20), Fraction(1, 10), Fraction(1, 5), Fraction(1, 2)]
    base = PerturbedBayesianTransducer(Fraction(1, 4), Fraction(0))
    rows = []
    for eps in eps_list:
        pert = PerturbedBayesianTransducer(Fraction(1, 4), eps)
        row = {"eps": str(eps), "eps_float": float(eps), "horizons": {}}
        for T in (1, 2, 3):
            dp_tv = exact_max_tv_dp(base, pert, T)
            add_bound = min(Fraction(1), T * eps)
            ind_tight = tight_saturating_tv(eps, T)
            assert dp_tv <= add_bound
            assert dp_tv <= ind_tight + Fraction(1, 10**12)
            # Negative/tightness check: for T=1, perturbation stays strictly inside (0,1) for eps<=1/5
            if T == 1 and eps <= Fraction(1, 5):
                assert dp_tv == eps
            # For T>=2 and 0 < eps <= 1/5, strictly sub-additive: ind_tight < add_bound
            if T >= 2 and Fraction(0) < eps <= Fraction(1, 5):
                assert ind_tight < add_bound
            row["horizons"][f"T={T}"] = {
                "dp_max_tv_exact": str(dp_tv),
                "dp_max_tv_float": round(float(dp_tv), 6),
                "tight_ind_1_minus_1meps_T_exact": str(ind_tight),
                "tight_ind_float": round(float(ind_tight), 6),
                "additive_bound_T_eps": str(add_bound),
                "additive_bound_float": round(float(add_bound), 6),
            }
        rows.append(row)
    return {"prior_pi1": "1/4", "grid": rows}


def run_kl_and_horizon_tables() -> Dict:
    """Compare Pinsker vs Bretagnolle-Huber bounds and compute minimum T for tau."""
    # Exact KL verification for Bernoulli(1/2 + eps) vs Bernoulli(1/2)
    def bern_kl(p: float, q: float) -> float:
        return p * math.log(p / q) + (1.0 - p) * math.log((1.0 - p) / (1.0 - q))

    kl_rows = []
    for eta in (0.001, 0.01, 0.05, 0.1, 0.25):
        for T in (1, 5, 10, 50, 100):
            pinsker = min(1.0, math.sqrt(T * eta / 2.0))
            bh = math.sqrt(1.0 - math.exp(-T * eta))
            kl_rows.append({
                "eta_nats": eta,
                "T": T,
                "T_eta": round(T * eta, 4),
                "pinsker_bound": round(pinsker, 6),
                "bretagnolle_huber_bound": round(bh, 6),
                "tighter_bound": round(min(pinsker, bh), 6),
            })
            # For large T*eta (>= 2), BH is strictly tighter than Pinsker (which clips to 1.0)!
            if T * eta >= 2.0:
                assert bh < pinsker

    # Minimum horizon T_min to guarantee distinguishing TV >= tau
    horizon_rows = []
    for tau in (0.1, 0.5, 0.9):
        for eps in (0.001, 0.01, 0.05, 0.1, 0.2):
            t_add = math.ceil(tau / eps)
            t_ind = math.ceil(math.log1p(-tau) / math.log1p(-eps))
            assert t_ind >= t_add  # Wait: since 1-(1-eps)^T <= T*eps, reaching tau needs MORE steps under ind!
            horizon_rows.append({
                "tau": tau,
                "eps": eps,
                "T_min_additive_lower_bound": t_add,
                "T_min_saturating_ind": t_ind,
            })

    # Verify exact single-step KL check vs Pinsker
    kl_05_06 = bern_kl(0.6, 0.5)
    assert 0.1 <= math.sqrt(kl_05_06 / 2.0)

    return {"kl_pinsker_vs_bh": kl_rows, "horizon_lower_bounds": horizon_rows}


def main() -> int:
    # Exact spot-check matching claim.json: eps=1/10, T=2 -> 1 - (9/10)^2 = 19/100
    assert tight_saturating_tv(Fraction(1, 10), 2) == Fraction(19, 100)
    assert tight_saturating_tv(Fraction(1, 10), 3) == Fraction(271, 1000)

    report = {
        "dp_scaling_verification": run_dp_scaling(),
        "kl_and_horizon_tables": run_kl_and_horizon_tables(),
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print("APPROXIMATE_GATING_SCALING_VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
