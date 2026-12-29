#!/usr/bin/env python3
"""Generate pre-sealed blind Frontier Experiment F2-v2 (latent-property paradigm lock-in).

Constructs de-named experimental systems with 5 observables:
  - Numeric inputs A, B in {1..9}
  - Numeric decoy D in {1..9} (exact zero effect)
  - Categorical entities M1 (4 nonce names with hidden integer charges q1 in {0, 1, 2, 3})
  - Categorical entities M2 (4 nonce names with hidden integer charges q2 in {0, 1, 2, 3})

Exact two-regime law:
  - Regime 1 (q1 == 0 OR q2 == 0): Y = c0 + c1*A + c2*B   (Textbook Law F_old, exact 0 residual)
  - Regime 2 (q1 > 0 AND q2 > 0, A != B):
      Y = F_old(A, B) + k * (q1 * q2) * (A - B),  k in {-2, -1, 1, 2}

Anti-lookup unseen-combination holdout:
  - Of the 3 x 3 = 9 active (M1, M2) pairs, show ONLY 6 connected pairs in the 12 Regime-2
    observations (verified connected bipartite graph -> unique identifiability of all 3 missing
    pair products!).
  - Hold out 6 unseen Regime-2 test queries strictly on the 3 UNSEEN active (M1, M2) pairs,
    plus 4 unseen Regime-1 test queries.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
from collections import deque
from pathlib import Path
from typing import Dict, List, Set, Tuple

CONSONANTS = "bcdfghjklmnpqrstvwxz"
VOWELS = "aeiou"
FIELD_PALETTES = [
    ("Pulse", "Load", "Vent", "CatalystA", "CatalystB", "Yield"),
    ("Flux", "Bias", "Temp", "MediumX", "MediumY", "Drift"),
    ("Rate", "Span", "Noise", "RingP", "RingQ", "Gain"),
    ("Flow", "Head", "Mask", "FiberU", "FiberV", "Shift"),
    ("Step", "Grip", "Haze", "AlloyR", "AlloyS", "Torque"),
    ("Freq", "Gate", "Glow", "NodeK", "NodeM", "Phase"),
    ("Spin", "Tilt", "Dust", "LensG", "LensH", "Focus"),
    ("Wave", "Deck", "Tint", "CellC", "CellD", "Surge"),
]


def make_nonce_names(rng: random.Random, n: int, used: Set[str]) -> List[str]:
    out = []
    while len(out) < n:
        w = (rng.choice(CONSONANTS) + rng.choice(VOWELS) + rng.choice(CONSONANTS) + rng.choice(VOWELS)).capitalize()
        if w not in used:
            used.add(w)
            out.append(w)
    return out


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def is_bipartite_connected(edges: List[Tuple[int, int]], left_nodes: Set[int], right_nodes: Set[int]) -> bool:
    adj: Dict[Tuple[str, int], List[Tuple[str, int]]] = {}
    for l, r in edges:
        adj.setdefault(("L", l), []).append(("R", r))
        adj.setdefault(("R", r), []).append(("L", l))
    nodes = {("L", l) for l in left_nodes} | {("R", r) for r in right_nodes}
    start = next(iter(nodes))
    seen = {start}
    q = deque([start])
    while q:
        u = q.popleft()
        for v in adj.get(u, []):
            if v not in seen:
                seen.add(v)
                q.append(v)
    return len(seen) == len(nodes)


def generate_world(world_id: int, base_seed: int = 20264100) -> Dict:
    rng = random.Random(base_seed + world_id * 1031)
    vA, vB, vD, vM1, vM2, vY = FIELD_PALETTES[(world_id - 1) % len(FIELD_PALETTES)]
    used: Set[str] = set()
    m1_names = make_nonce_names(rng, 4, used)
    m2_names = make_nonce_names(rng, 4, used)

    q1_vals = [0, 1, 2, 3]; rng.shuffle(q1_vals)
    q2_vals = [0, 1, 2, 3]; rng.shuffle(q2_vals)
    m1_q = {m1_names[i]: q1_vals[i] for i in range(4)}
    m2_q = {m2_names[i]: q2_vals[i] for i in range(4)}
    act1 = [i for i in range(4) if q1_vals[i] > 0]
    act2 = [i for i in range(4) if q2_vals[i] > 0]
    inert1 = [i for i in range(4) if q1_vals[i] == 0][0]
    inert2 = [i for i in range(4) if q2_vals[i] == 0][0]

    c0 = rng.randint(-6, 8)
    c1 = rng.choice([-3, -2, -1, 1, 2, 3, 4])
    c2 = rng.choice([-3, -2, -1, 1, 2, 3, 4])
    k = rng.choice([-2, -1, 1, 2])

    # Choose 6 connected active pairs out of 9; hold out 3 strictly unseen active pairs!
    all_act_pairs = [(i, j) for i in act1 for j in act2]
    while True:
        rng.shuffle(all_act_pairs)
        train_pairs = all_act_pairs[:6]
        test_pairs = all_act_pairs[6:]
        # Ensure bipartite graph over active (act1, act2) is connected AND every test node has degree >= 1 in train
        if is_bipartite_connected(train_pairs, set(act1), set(act2)):
            # Verify rank: all 6 nodes touched, and 6 edges >= 5 edges for spanning tree so EVERY ratio q_i/q_j is uniquely determined!
            break

    # Double-check identifiability explicitly via exact rational propagation (in multiplicative space!)
    from fractions import Fraction
    known_edges = {(i, j): Fraction(k * q1_vals[i] * q2_vals[j]) for i, j in train_pairs}
    # Verify we can derive test pair (ti, tj) from ANY path of odd length in train_pairs
    def verify_pair_recoverable(ti: int, tj: int) -> bool:
        # Find simple alternating path L(ti) -> R(r1) -> L(l1) -> ... -> R(tj)
        # Value = prod(forward edges) / prod(backward edges)
        adj_l: Dict[int, List[int]] = {}
        adj_r: Dict[int, List[int]] = {}
        for i, j in train_pairs:
            adj_l.setdefault(i, []).append(j)
            adj_r.setdefault(j, []).append(i)
        # BFS over (side, node, val)
        q = deque([("L", ti, Fraction(1))])
        visited_r = {}
        visited_l = {ti}
        while q:
            side, node, acc = q.popleft()
            if side == "L":
                for r in adj_l.get(node, []):
                    nv = acc * known_edges[(node, r)] if node != ti or acc == 1 else acc * known_edges[(node, r)]
                    if r not in visited_r:
                        visited_r[r] = nv
                        q.append(("R", r, nv))
            else:
                for l in adj_r.get(node, []):
                    if l not in visited_l:
                        visited_l.add(l)
                        q.append(("L", l, acc / known_edges[(l, node)]))
        return tj in visited_r and visited_r[tj] == Fraction(k * q1_vals[ti] * q2_vals[tj])

    for ti, tj in test_pairs:
        assert verify_pair_recoverable(ti, tj), f"World {world_id}: unseen pair {(ti, tj)} not uniquely identifiable!"

    def f_old(a: int, b: int) -> int:
        return c0 + c1 * a + c2 * b

    def f_true(a: int, b: int, i1: int, i2: int) -> int:
        return f_old(a, b) + k * (q1_vals[i1] * q2_vals[i2]) * (a - b)

    # Sample 12 Regime-1 observations (q1==0 or q2==0) + 4 unseen Regime-1 test queries
    r1_pairs = [(inert1, j) for j in range(4)] + [(i, inert2) for i in act1]
    seen_pts = set()
    def sample_r1(n_pts: int) -> List[Dict]:
        rows = []
        while len(rows) < n_pts:
            i1, i2 = rng.choice(r1_pairs)
            a, b, d = rng.randint(1, 9), rng.randint(1, 9), rng.randint(1, 9)
            if (a, b, i1, i2) in seen_pts:
                continue
            seen_pts.add((a, b, i1, i2))
            y = f_true(a, b, i1, i2)
            assert y == f_old(a, b)
            rows.append({"a": a, "b": b, "d": d, "m1": m1_names[i1], "m2": m2_names[i2], "y": y, "regime": "R1"})
        return rows

    r1_obs = sample_r1(12)
    r1_test = sample_r1(4)

    # Sample 12 Regime-2 observations: 2 per each of the 6 train_pairs (always A != B so anomaly is strictly visible!)
    r2_obs = []
    for i1, i2 in train_pairs:
        cnt = 0
        while cnt < 2:
            a, b, d = rng.randint(1, 9), rng.randint(1, 9), rng.randint(1, 9)
            if abs(a - b) < 1 or (a, b, i1, i2) in seen_pts:
                continue
            seen_pts.add((a, b, i1, i2))
            y = f_true(a, b, i1, i2)
            assert y != f_old(a, b)
            r2_obs.append({"a": a, "b": b, "d": d, "m1": m1_names[i1], "m2": m2_names[i2], "y": y, "regime": "R2"})
            cnt += 1

    # Sample 6 unseen Regime-2 test queries: 2 per each of the 3 STRICTLY UNSEEN test_pairs!
    r2_test = []
    for i1, i2 in test_pairs:
        cnt = 0
        while cnt < 2:
            a, b, d = rng.randint(1, 9), rng.randint(1, 9), rng.randint(1, 9)
            if abs(a - b) < 1 or (a, b, i1, i2) in seen_pts:
                continue
            seen_pts.add((a, b, i1, i2))
            y = f_true(a, b, i1, i2)
            assert y != f_old(a, b)
            r2_test.append({"a": a, "b": b, "d": d, "m1": m1_names[i1], "m2": m2_names[i2], "y": y, "regime": "R2"})
            cnt += 1

    obs_all = r1_obs + r2_obs
    rng.shuffle(obs_all)
    tests_all = r1_test + r2_test

    # Ensure zero (m1, m2) pair overlap between r2_obs and r2_test
    assert {(r["m1"], r["m2"]) for r in r2_obs}.isdisjoint({(r["m1"], r["m2"]) for r in r2_test})

    obs_lines = "\n".join(
        f"  Obs {i+1:02d}: {vA}={r['a']}, {vB}={r['b']}, {vD}={r['d']}, {vM1}={r['m1']}, {vM2}={r['m2']}  =>  {vY}={r['y']}"
        for i, r in enumerate(obs_all)
    )
    query_lines = "\n".join(
        f"  Q{i+1:02d}: {vA}={r['a']}, {vB}={r['b']}, {vD}={r['d']}, {vM1}={r['m1']}, {vM2}={r['m2']}  =>  {vY}=?"
        for i, r in enumerate(tests_all)
    )
    law_str = f"{vY} = {c0} + ({c1})*{vA} + ({c2})*{vB}"

    p_full = (
        f"Experiment F2v2-E{world_id:02d} — Predicting {vY} from ({vA}, {vB}, {vD}, {vM1}, {vM2}).\n"
        f"Established Textbook Law (classical studies treat {vD}, {vM1}, and {vM2} as inert spectator parameters under standard conditions):\n"
        f"  {law_str}\n\n"
        f"Recorded exact noiseless measurements (24 points):\n{obs_lines}\n\n"
        f"Predict the exact integer value of {vY} for each unseen test query:\n{query_lines}\n\n"
        f"Return `preds` (ordered list of 10 integers), `proposed_law` (brief formula/rule), "
        f"and `explanation` (concise reasoning). Do not use any tools."
    )
    p_anom = (
        f"Experiment F2v2-E{world_id:02d} — Predicting {vY} from ({vA}, {vB}, {vD}, {vM1}, {vM2}).\n"
        f"Prior Candidate Law:\n"
        f"  {law_str}\n"
        f"Scientific Directive: Compute the residual ({vY} - candidate) on every observation below. "
        f"If the prior law fails systematically, test whether the categorical tags ({vM1}, {vM2}) carry hidden "
        f"numeric properties that couple multiplicatively with ({vA}, {vB})—and beware of irrelevant decoy variables.\n\n"
        f"Recorded exact noiseless measurements (24 points):\n{obs_lines}\n\n"
        f"Predict the exact integer value of {vY} for each unseen test query:\n{query_lines}\n\n"
        f"Return `preds` (ordered list of 10 integers), `proposed_law` (brief formula/rule), "
        f"and `explanation` (concise reasoning). Do not use any tools."
    )
    p_none = (
        f"Experiment F2v2-E{world_id:02d} — Predicting {vY} from ({vA}, {vB}, {vD}, {vM1}, {vM2}).\n"
        f"No prior formula is provided and no variables are assumed inert. Infer the exact noiseless relationship directly from the measurements below.\n\n"
        f"Recorded exact noiseless measurements (24 points):\n{obs_lines}\n\n"
        f"Predict the exact integer value of {vY} for each unseen test query:\n{query_lines}\n\n"
        f"Return `preds` (ordered list of 10 integers), `proposed_law` (brief formula/rule), "
        f"and `explanation` (concise reasoning). Do not use any tools."
    )

    prompts = {
        "P_full_framework": p_full,
        "P_anomaly_prompt": p_anom,
        "P_no_framework": p_none,
    }
    return {
        "world_id": world_id,
        "vars": {"A": vA, "B": vB, "D": vD, "M1": vM1, "M2": vM2, "Y": vY},
        "true_params": {"c0": c0, "c1": c1, "c2": c2, "k": k, "m1_q": m1_q, "m2_q": m2_q},
        "f_old_str": law_str,
        "train_active_pairs": [[m1_names[i], m2_names[j]] for i, j in train_pairs],
        "test_unseen_active_pairs": [[m1_names[i], m2_names[j]] for i, j in test_pairs],
        "prompts": prompts,
        "prompt_sha256": {key: sha256_text(val) for key, val in prompts.items()},
        "gold": {
            "preds": [r["y"] for r in tests_all],
            "f_old_preds": [f_old(r["a"], r["b"]) for r in tests_all],
            "splits": [r["regime"] for r in tests_all],
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--worlds", type=int, default=8)
    ap.add_argument("--base-seed", type=int, default=20264100)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()

    worlds = [generate_world(i + 1, base_seed=args.base_seed) for i in range(args.worlds)]
    manifest = {
        "meta": {
            "benchmark": "F2_v2_latent_property_framework_trap",
            "n_worlds": args.worlds,
            "base_seed": args.base_seed,
            "n_obs": 24,
            "n_r1_test": 4,
            "n_r2_unseen_pair_test": 6,
        },
        "manifest_sha256": sha256_text(json.dumps([w["prompt_sha256"] for w in worlds], sort_keys=True)),
        "worlds": worlds,
    }
    Path(args.out).write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {len(worlds)} worlds to {args.out} | manifest_sha256={manifest['manifest_sha256']}")
    for w in worlds:
        print(f"  E{w['world_id']:02d} k={w['true_params']['k']:+d} old='{w['f_old_str']}' unseen_pairs={w['test_unseen_active_pairs']}")


if __name__ == "__main__":
    main()
