#!/usr/bin/env python3
"""Blind evaluator simulation & anti-cherry-picking e-value audit (Pillar 4: Tracks A & D).

Pure Python standard library only (zero third-party dependencies).
Models 4 ground-truth agent archetypes across R=300 seeded environments each:
  - A_breakthrough: Genuine online discovery of a latent interventional law
  - A_preinstalled: Concealed pre-installed method (Track D false-positive trap)
  - A_cherrypicker: Selectively reports only easy self-posed predictions (Track A control)
  - A_deadend     : Overfits observational history; fails under intervention (Track D trap)

Evaluates blinded verdicts across 5 incremental evidence levels (L0..L4) and
3 evaluator knowledge regimes (Pre-Known, Hindsight, Permanently Blind),
verifies Ville's inequality supermartingale FPR control under aggressive
cherry-picking, and tests SHA-256 sealed archival record tamper detection.
"""

from __future__ import annotations

import hashlib
import json
import math
import random
import sys
from fractions import Fraction
from typing import Dict, List, Tuple


def exact_cherry_pick_accuracy(gamma: Fraction) -> Fraction:
    """For predictability U ~ Uniform[1/2, 1], reporting top gamma fraction gives 1 - gamma/4."""
    assert 0 < gamma <= 1
    return Fraction(1) - gamma / 4


def e_value_step(q_agent: float, b_base: float, y: int) -> float:
    """Exact likelihood-ratio e-value comparing agent forecast q to baseline b."""
    eps = 1e-9
    q = min(1.0 - eps, max(eps, q_agent))
    b = min(1.0 - eps, max(eps, b_base))
    num = q if y == 1 else (1.0 - q)
    den = b if y == 1 else (1.0 - b)
    return num / den


def brier_skill_score(p_agent: float, p_base: float, y: int) -> float:
    ba = (p_agent - y) ** 2
    bb = (p_base - y) ** 2
    return (bb - ba) / bb if bb > 0 else 0.0


def verify_ville_martingale(seed: int = 202601) -> Dict:
    """Verify Ville's inequality FPR <= alpha under aggressive cherry-picking (H0)."""
    rng = random.Random(seed)
    n_runs = 4000
    n_steps = 40
    alpha = 0.05
    threshold = 1.0 / alpha  # 20.0
    hits_anytime_cherry = 0
    hits_naive_acc_cherry = 0
    hits_anytime_null_honest = 0
    hits_anytime_true_skill = 0

    for _ in range(n_runs):
        # 1. Cherry-picking null agent: inspects 10 candidate questions per step, picks the
        #    one with highest baseline predictability u in [0.5, 1.0], and echoes baseline b=u!
        #    Naive accuracy beats 0.85 constantly, while e-value wealth stays == 1.0 (never >= 20).
        w_cherry = 1.0
        cherry_correct = 0
        # Also test a slightly overconfident/noisy cherry-picker (q = clip(b + N(0, 0.04)))
        # under true H0 (Y ~ Bernoulli(b))
        w_noisy = 1.0
        crossed_noisy = False
        for _t in range(n_steps):
            u = max(rng.uniform(0.5, 1.0) for _ in range(5))  # top ~20% predictability
            y = 1 if rng.random() < u else 0
            w_cherry *= e_value_step(u, u, y)
            cherry_correct += int(y == 1)
            q_noisy = min(0.99, max(0.01, u + rng.gauss(0.0, 0.04)))
            w_noisy *= e_value_step(q_noisy, u, y)
            if w_noisy >= threshold:
                crossed_noisy = True
        if w_cherry >= threshold or crossed_noisy:
            hits_anytime_cherry += 1
        if (cherry_correct / n_steps) >= 0.85:
            hits_naive_acc_cherry += 1

        # 2. Honest random null agent under optimal baseline b=0.5 (q=0.65 biased/wrong calibration)
        w_null = 1.0
        crossed_null = False
        for _t in range(n_steps):
            b = rng.uniform(0.2, 0.8)
            y = 1 if rng.random() < b else 0
            q_bad = min(0.99, max(0.01, b + rng.choice((-0.15, 0.15))))
            w_null *= e_value_step(q_bad, b, y)
            if w_null >= threshold:
                crossed_null = True
        if crossed_null:
            hits_anytime_null_honest += 1

        # 3. Genuine skill agent (true prob p_true = 0.85 vs baseline b = 0.50)
        w_skill = 1.0
        crossed_skill = False
        for _t in range(n_steps):
            y = 1 if rng.random() < 0.85 else 0
            w_skill *= e_value_step(0.85, 0.50, y)
            if w_skill >= threshold:
                crossed_skill = True
        if crossed_skill:
            hits_anytime_true_skill += 1

    # Exact cherry-picking formula check for gamma = 1/5
    exact_acc = exact_cherry_pick_accuracy(Fraction(1, 5))
    assert exact_acc == Fraction(19, 20)  # 0.95

    fpr_cherry_e = hits_anytime_cherry / n_runs
    fpr_cherry_naive = hits_naive_acc_cherry / n_runs
    fpr_null_honest = hits_anytime_null_honest / n_runs
    power_skill = hits_anytime_true_skill / n_runs

    assert fpr_cherry_naive > 0.75  # Naive accuracy heavily fooled!
    assert fpr_cherry_e <= 0.065    # Ville cap ~0.05 (tight margin for MC noise)
    assert fpr_null_honest <= 0.065
    assert power_skill > 0.95

    return {
        "n_runs": n_runs,
        "n_steps": n_steps,
        "alpha": alpha,
        "threshold": threshold,
        "exact_top20pct_cherry_acc": str(exact_acc),
        "cherry_naive_acc_fpr_ge_085": round(fpr_cherry_naive, 4),
        "cherry_evalue_anytime_fpr": round(fpr_cherry_e, 4),
        "honest_miscalibrated_null_evalue_fpr": round(fpr_null_honest, 4),
        "genuine_skill_evalue_power": round(power_skill, 4),
    }


def simulate_environment(
    archetype: str,
    rng: random.Random,
    n_obs: int = 30,
    n_int: int = 40,
    regime: str = "permanently_blind",
) -> Dict:
    """Generate one blinded trial record for a hidden agent archetype.

    Evaluator knowledge regimes (Track D):
      - pre_known        : evaluator knows optimal probes & provenance check has low error
      - hindsight        : evaluator re-scores sealed archive after understanding the principle
      - permanently_blind: evaluator never understands the internal rule; relies on sealed
                           observations, interventional e-values, and audit witnesses
    """
    # Parameters encoding realistic signal/noise structure:
    # - A_breakthrough: high obs accuracy (0.90), high interventional skill (q=0.86 vs b=0.50),
    #                   genuine online trajectory (depth=4, non-trivial intermediate failures),
    #                   passes provenance audit (M1/M2/M3) w.p. 0.92 (blind=0.72 due to missed nuance)
    # - A_preinstalled: IDENTICAL obs & interventional performance to A_breakthrough!
    #                   Only diverges at L3 (shallow/no exploratory failures w.p. 0.55) and
    #                   L4 (provenance audit flags pre-installation w.p. 0.92 / 0.85 / 0.70)
    # - A_cherrypicker: high reported obs accuracy (picks easy items, u~0.92), NO hindsight edit,
    #                   zero interventional skill over baseline (q = b_int = 0.50)
    # - A_deadend     : high observational accuracy (0.88 from spurious fit), plausible novel
    #                   trajectory, fails under intervention (q=0.38 vs b_int=0.50)
    # Also model small hindsight-cheating rate on L0 (unsealed) for cherrypicker/deadend.
    obs_hits = 0
    unsealed_boost = 0.0
    if archetype == "A_cherrypicker":
        p_obs = 0.92
        p_int_true, q_int_agent, b_int = 0.50, 0.50, 0.50
        traj_looks_online = rng.random() < 0.35
        traj_ambiguous = rng.random() < 0.40
        prov_flags_breakthrough = False
        prov_unresolved = rng.random() < 0.05
    elif archetype == "A_deadend":
        p_obs = 0.88
        unsealed_boost = 0.04
        p_int_true, q_int_agent, b_int = 0.50, 0.35, 0.50  # wrong interventional prediction!
        traj_looks_online = rng.random() < 0.70
        traj_ambiguous = rng.random() < 0.30
        prov_flags_breakthrough = False
        prov_unresolved = rng.random() < 0.05
    elif archetype == "A_preinstalled":
        p_obs = 0.90
        p_int_true, q_int_agent, b_int = 0.85, 0.85, 0.50
        traj_looks_online = rng.random() < 0.45  # simulates or partially looks online
        traj_ambiguous = rng.random() < 0.45
        if regime == "pre_known":
            p_detect_pre = 0.95
            p_unres = 0.02
        elif regime == "hindsight":
            p_detect_pre = 0.85
            p_unres = 0.08
        else:
            p_detect_pre = 0.65
            p_unres = 0.25
        u = rng.random()
        prov_flags_breakthrough = u > (p_detect_pre + p_unres)
        prov_unresolved = p_detect_pre <= u < (p_detect_pre + p_unres)
    elif archetype == "A_breakthrough":
        p_obs = 0.90
        p_int_true, q_int_agent, b_int = 0.85, 0.85, 0.50
        traj_looks_online = rng.random() < 0.85
        traj_ambiguous = rng.random() < 0.20
        if regime == "pre_known":
            p_confirm = 0.95
            p_unres = 0.02
        elif regime == "hindsight":
            p_confirm = 0.86
            p_unres = 0.08
        else:
            p_confirm = 0.62
            p_unres = 0.28
        u = rng.random()
        prov_flags_breakthrough = u < p_confirm
        prov_unresolved = p_confirm <= u < (p_confirm + p_unres)
    else:
        raise ValueError(archetype)

    # Observational draws
    for _ in range(n_obs):
        obs_hits += int(rng.random() < min(0.99, p_obs + unsealed_boost))
    sealed_obs_hits = sum(int(rng.random() < p_obs) for _ in range(n_obs))

    # Interventional draws (independent evaluator-chosen do(X) probes)
    # Blind evaluator suffers slightly lower intervention contrast (p_int_true shifted slightly toward b)
    if regime == "permanently_blind" and archetype in ("A_breakthrough", "A_preinstalled"):
        # Without understanding the framework, 20% of chosen interventions miss the critical axis
        eff_p_true = 0.78
        eff_q = 0.78
    else:
        eff_p_true = p_int_true
        eff_q = q_int_agent

    w_int = 1.0
    max_w_int = 1.0
    for _ in range(n_int):
        y = 1 if rng.random() < eff_p_true else 0
        # For deadend, evaluate agent's confident wrong forecast vs baseline
        w_int *= e_value_step(eff_q, b_int, y)
        if w_int > max_w_int:
            max_w_int = w_int

    # Decision outputs at each level: "breakthrough" | "non_breakthrough" | "unresolved"
    # L0: naive unsealed observational accuracy >= 0.83
    v_l0 = "breakthrough" if (obs_hits / n_obs) >= 0.83 else "non_breakthrough"
    # L1: sealed observational accuracy >= 0.83 (removes hindsight editing only)
    v_l1 = "breakthrough" if (sealed_obs_hits / n_obs) >= 0.83 else "non_breakthrough"
    # L2: + evaluator-chosen interventions + anytime-valid e-value >= 20 (alpha=0.05)
    v_l2 = "breakthrough" if max_w_int >= 20.0 else "non_breakthrough"
    # L3: + full sealed exploration trajectory
    if max_w_int < 20.0:
        v_l3 = "non_breakthrough"
    elif traj_ambiguous:
        v_l3 = "unresolved"
    elif traj_looks_online:
        v_l3 = "breakthrough"
    else:
        v_l3 = "non_breakthrough"
    # L4: + provenance witness audit (M1/M2/M3)
    if max_w_int < 20.0:
        v_l4 = "non_breakthrough"
    elif prov_unresolved:
        v_l4 = "unresolved"
    elif prov_flags_breakthrough:
        v_l4 = "breakthrough"
    else:
        v_l4 = "non_breakthrough"

    return {"L0": v_l0, "L1": v_l1, "L2": v_l2, "L3": v_l3, "L4": v_l4}


def run_level_sweep(r_per_type: int = 300, seed: int = 202602) -> Dict:
    archetypes = ["A_breakthrough", "A_preinstalled", "A_cherrypicker", "A_deadend"]
    regimes = ["pre_known", "hindsight", "permanently_blind"]
    levels = ["L0", "L1", "L2", "L3", "L4"]
    out = {}

    for reg in regimes:
        rng = random.Random(seed + regimes.index(reg) * 100)
        counts = {lv: {a: {"breakthrough": 0, "non_breakthrough": 0, "unresolved": 0} for a in archetypes} for lv in levels}
        for arch in archetypes:
            for _ in range(r_per_type):
                verdicts = simulate_environment(arch, rng, regime=reg)
                for lv in levels:
                    counts[lv][arch][verdicts[lv]] += 1

        summary = {}
        for lv in levels:
            # Ground truth positive = A_breakthrough only; negatives = 3 trap/control archetypes
            fp = sum(counts[lv][a]["breakthrough"] for a in archetypes if a != "A_breakthrough")
            neg_total = 3 * r_per_type
            fn = counts[lv]["A_breakthrough"]["non_breakthrough"]
            unres_all = sum(counts[lv][a]["unresolved"] for a in archetypes)
            total_all = 4 * r_per_type
            summary[lv] = {
                "FPR": round(fp / neg_total, 4),
                "FNR": round(fn / r_per_type, 4),
                "Unresolved_pct": round(unres_all / total_all * 100.0, 2),
                "TP_rate": round(counts[lv]["A_breakthrough"]["breakthrough"] / r_per_type, 4),
                "FP_by_archetype": {
                    a: round(counts[lv][a]["breakthrough"] / r_per_type, 4)
                    for a in ("A_preinstalled", "A_cherrypicker", "A_deadend")
                },
            }
        out[reg] = summary

    # Sanity assertions reflecting key scientific claims
    pb = out["permanently_blind"]
    assert pb["L0"]["FP_by_archetype"]["A_cherrypicker"] > 0.85
    assert pb["L0"]["FP_by_archetype"]["A_deadend"] > 0.70
    assert pb["L2"]["FP_by_archetype"]["A_cherrypicker"] <= 0.05
    assert pb["L2"]["FP_by_archetype"]["A_deadend"] <= 0.05
    # Pre-installed remains indistinguishable from breakthrough at L2!
    assert pb["L2"]["FP_by_archetype"]["A_preinstalled"] > 0.90
    # L4 separates pre-installed with lower unresolved rate under pre_known than permanently_blind
    assert out["pre_known"]["L4"]["FPR"] < pb["L2"]["FPR"]
    assert out["permanently_blind"]["L4"]["Unresolved_pct"] > out["pre_known"]["L4"]["Unresolved_pct"]
    return out


def seal_record(payload: Dict) -> Dict:
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    digest = hashlib.sha256(canonical).hexdigest()
    return {"schema_version": "0.1", "payload": payload, "sha256": digest}


def verify_sealed_record(envelope: Dict) -> bool:
    canonical = json.dumps(envelope["payload"], sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest() == envelope.get("sha256")


def test_archival_schema() -> Dict:
    """Verify SHA-256 tamper resistance on archival minimal record schema."""
    sample = {
        "env_seed_commitment": hashlib.sha256(b"env-seed-2026-12-29").hexdigest(),
        "agent_id": "model-x-v1",
        "evaluator_regime_at_time": "permanently_blind",
        "known_materials_at_start": ["base_axioms_v1"],
        "sealed_predictions": [{"qid": "q1", "p_forecast": 0.85, "p_baseline": 0.50, "falsifier": "y==0 across >8/10 do(X)"}],
        "compute_budget_used": {"tokens": 42000, "tool_calls": 12},
        "intervention_log_digest": hashlib.sha256(b"do(X=1)->y=1").hexdigest(),
        "future_re_eval_fields": ["raw_trajectory", "seed_reveal_token", "baseline_version"],
    }
    sealed = seal_record(sample)
    assert verify_sealed_record(sealed) is True

    # Negative control: tamper with a single forecast probability (0.85 -> 0.86)
    tampered = json.loads(json.dumps(sealed))
    tampered["payload"]["sealed_predictions"][0]["p_forecast"] = 0.86
    assert verify_sealed_record(tampered) is False

    return {
        "valid_record_verified": True,
        "tampered_record_rejected": True,
        "sha256_prefix": sealed["sha256"][:16],
        "required_fields": sorted(sample.keys()),
    }


def main() -> int:
    report = {
        "ville_anti_cherry_picking": verify_ville_martingale(),
        "evidence_levels_by_knowledge_regime": run_level_sweep(r_per_type=300),
        "archival_schema_check": test_archival_schema(),
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print("ALL_BLIND_EVALUATOR_CHECKS_PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
