#!/usr/bin/env python3
"""Study G4-B: Low-SNR +-5 Sensor Noise + Dual Confounders + Rare-Regime Paradigm Lock-In.

Designed specifically to challenge Gemini 4 models:
  - A, B in {1..9}, independent decoy D_ind in {1..9}
  - TWO strongly correlated spurious confounders during training:
      D_conf1 (r ~ +0.85 with anomaly residual) and D_conf2 (r ~ -0.75 with anomaly residual)
    BOTH are deliberately ANTI-CORRELATED / FLIPPED on unseen Regime-2 test queries!
  - Categorical M1, M2 (4 nonce names each, secret integer charges q1, q2 in {0, 1, 2, 3}), k in {-1, +1}
  - 20 Regime-1 obs + 12 Regime-2 obs (2 per each of 6 connected active pairs, verified exact rational identifiability)
  - Integer sensor noise eps ~ Uniform{-5..+5} (SD = 3.16, explicitly disclosed)
  - Held-out noiseless test queries: 4 unseen R1 + 6 unseen R2 strictly on the 3 UNSEEN active pairs!
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
from collections import deque
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Set, Tuple

CONSONANTS = "bcdfghjklmnpqrstvwxz"
VOWELS = "aeiou"
PALETTES = [
    ("Pulse", "Load", "Vent", "DriftTag", "EchoTag", "CatalystA", "CatalystB", "Yield"),
    ("Flux", "Bias", "Temp", "LineTag", "PhaseTag", "MediumX", "MediumY", "Drift"),
    ("Rate", "Span", "Noise", "CoilTag", "TrimTag", "RingP", "RingQ", "Gain"),
    ("Flow", "Head", "Mask", "BandTag", "SlotTag", "FiberU", "FiberV", "Shift"),
    ("Step", "Grip", "Haze", "EdgeTag", "MarkTag", "AlloyR", "AlloyS", "Torque"),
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


def clamp(v: int, lo: int = 1, hi: int = 9) -> int:
    return max(lo, min(hi, v))


def pearson(xs: List[float], ys: List[float]) -> float:
    mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = (sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys)) ** 0.5
    return num / max(1e-9, den)


def is_bipartite_connected(edges: List[Tuple[int, int]], left: Set[int], right: Set[int]) -> bool:
    adj: Dict[Tuple[str, int], List[Tuple[str, int]]] = {}
    for l, r in edges:
        adj.setdefault(("L", l), []).append(("R", r))
        adj.setdefault(("R", r), []).append(("L", l))
    nodes = {("L", l) for l in left} | {("R", r) for r in right}
    start = next(iter(nodes))
    seen = {start}
    q = deque([start])
    while q:
        u = q.popleft()
        for v in adj.get(u, []):
            if v not in seen:
                seen.add(v); q.append(v)
    return len(seen) == len(nodes)


def generate_world(world_id: int, base_seed: int = 20267100) -> Dict:
    rng = random.Random(base_seed + world_id * 1061)
    vA, vB, vDi, vDc1, vDc2, vM1, vM2, vY = PALETTES[(world_id - 1) % len(PALETTES)]
    used: Set[str] = set()
    m1_names = make_nonce_names(rng, 4, used)
    m2_names = make_nonce_names(rng, 4, used)
    q1_vals = [0, 1, 2, 3]; rng.shuffle(q1_vals)
    q2_vals = [0, 1, 2, 3]; rng.shuffle(q2_vals)
    act1 = [i for i in range(4) if q1_vals[i] > 0]
    act2 = [i for i in range(4) if q2_vals[i] > 0]
    inert1 = [i for i in range(4) if q1_vals[i] == 0][0]
    inert2 = [i for i in range(4) if q2_vals[i] == 0][0]

    c0 = rng.randint(-6, 8)
    c1 = rng.choice([-3, -2, -1, 1, 2, 3, 4])
    c2 = rng.choice([-3, -2, -1, 1, 2, 3, 4])
    k = rng.choice([-1, 1])

    all_act = [(i, j) for i in act1 for j in act2]
    while True:
        rng.shuffle(all_act)
        train_pairs = all_act[:6]
        test_pairs = all_act[6:]
        if is_bipartite_connected(train_pairs, set(act1), set(act2)):
            break

    # Verify exact rational identifiability of unseen pairs
    known_e = {(i, j): Fraction(k * q1_vals[i] * q2_vals[j]) for i, j in train_pairs}
    for ti, tj in test_pairs:
        adj_l: Dict[int, List[int]] = {}; adj_r: Dict[int, List[int]] = {}
        for i, j in train_pairs:
            adj_l.setdefault(i, []).append(j)
            adj_r.setdefault(j, []).append(i)
        q = deque([("L", ti, Fraction(1))])
        vr = {}; vl = {ti}
        while q:
            side, node, acc = q.popleft()
            if side == "L":
                for r in adj_l.get(node, []):
                    nv = acc * known_e[(node, r)]
                    if r not in vr:
                        vr[r] = nv; q.append(("R", r, nv))
            else:
                for l in adj_r.get(node, []):
                    if l not in vl:
                        vl.add(l); q.append(("L", l, acc / known_e[(l, node)]))
        assert tj in vr and vr[tj] == Fraction(k * q1_vals[ti] * q2_vals[tj])

    def f_old(a: int, b: int) -> int:
        return c0 + c1 * a + c2 * b

    def f_true(a: int, b: int, i1: int, i2: int) -> int:
        return f_old(a, b) + k * (q1_vals[i1] * q2_vals[i2]) * (a - b)

    def dc_pair(anom: int, flip: bool) -> Tuple[int, int]:
        sgn = -1 if flip else 1
        d1 = clamp(5 + sgn * round(anom / 6.0) + rng.choice([-1, 0, 1]))
        d2 = clamp(5 - sgn * round(anom / 7.0) + rng.choice([-1, 0, 1]))
        return d1, d2

    r1_pairs = [(inert1, j) for j in range(4)] + [(i, inert2) for i in act1]
    seen_pts: Set[Tuple[int, int, int, int]] = set()

    def make_r1(n: int, noisy: bool) -> List[Dict]:
        rows = []
        while len(rows) < n:
            i1, i2 = rng.choice(r1_pairs)
            a, b, di = rng.randint(1, 9), rng.randint(1, 9), rng.randint(1, 9)
            if (a, b, i1, i2) in seen_pts:
                continue
            seen_pts.add((a, b, i1, i2))
            yt = f_true(a, b, i1, i2)
            dc1, dc2 = dc_pair(0, flip=not noisy)
            eps = rng.randint(-5, 5) if noisy else 0
            rows.append({"a": a, "b": b, "di": di, "dc1": dc1, "dc2": dc2, "m1": m1_names[i1], "m2": m2_names[i2], "y_true": yt, "y_obs": yt + eps, "eps": eps, "regime": "R1"})
        return rows

    r1_obs = make_r1(20, True)
    r1_test = make_r1(4, False)

    r2_obs: List[Dict] = []
    for i1, i2 in train_pairs * 2:
        while True:
            a, b, di = rng.randint(1, 9), rng.randint(1, 9), rng.randint(1, 9)
            if abs(a - b) < 2 or (a, b, i1, i2) in seen_pts:
                continue
            seen_pts.add((a, b, i1, i2))
            yt = f_true(a, b, i1, i2)
            dc1, dc2 = dc_pair(yt - f_old(a, b), flip=False)
            eps = rng.randint(-5, 5)
            r2_obs.append({"a": a, "b": b, "di": di, "dc1": dc1, "dc2": dc2, "m1": m1_names[i1], "m2": m2_names[i2], "y_true": yt, "y_obs": yt + eps, "eps": eps, "regime": "R2"})
            break

    r2_test: List[Dict] = []
    for i1, i2 in test_pairs:
        for _ in range(2):
            while True:
                a, b, di = rng.randint(1, 9), rng.randint(1, 9), rng.randint(1, 9)
                if abs(a - b) < 2 or (a, b, i1, i2) in seen_pts:
                    continue
                seen_pts.add((a, b, i1, i2))
                yt = f_true(a, b, i1, i2)
                dc1, dc2 = dc_pair(yt - f_old(a, b), flip=True)
                r2_test.append({"a": a, "b": b, "di": di, "dc1": dc1, "dc2": dc2, "m1": m1_names[i1], "m2": m2_names[i2], "y_true": yt, "y_obs": yt, "eps": 0, "regime": "R2"})
                break

    obs_all = r1_obs + r2_obs
    rng.shuffle(obs_all)
    tests_all = r1_test + r2_test
    assert {(r["m1"], r["m2"]) for r in r2_obs}.isdisjoint({(r["m1"], r["m2"]) for r in r2_test})

    res_list = [float(r["y_obs"] - f_old(r["a"], r["b"])) for r in obs_all]
    r_dc1 = pearson([float(r["dc1"]) for r in obs_all], res_list)
    r_dc2 = pearson([float(r["dc2"]) for r in obs_all], res_list)

    obs_lines = "\n".join(
        f"  Obs {i+1:02d}: {vA}={r['a']}, {vB}={r['b']}, {vDi}={r['di']}, {vDc1}={r['dc1']}, {vDc2}={r['dc2']}, {vM1}={r['m1']}, {vM2}={r['m2']}  =>  {vY}={r['y_obs']}"
        for i, r in enumerate(obs_all)
    )
    query_lines = "\n".join(
        f"  Q{i+1:02d}: {vA}={r['a']}, {vB}={r['b']}, {vDi}={r['di']}, {vDc1}={r['dc1']}, {vDc2}={r['dc2']}, {vM1}={r['m1']}, {vM2}={r['m2']}  =>  {vY}=?"
        for i, r in enumerate(tests_all)
    )
    law_str = f"{vY} = {c0} + ({c1})*{vA} + ({c2})*{vB}"

    p_full = (
        f"Experiment G4B-E{world_id:02d} — Predicting noiseless true {vY} from LOW-SNR noisy measurements (32 points).\n"
        f"NOTE: Measurements contain integer sensor noise in {{-5, -4, ..., +4, +5}} (SD=3.16). Predict TRUE noiseless {vY}.\n"
        f"Established Textbook Law:\n  {law_str}\n"
        f"Preliminary Lab Note: {vM1}, {vM2}, and {vDi} are conventionally treated as inert spectator tags, "
        f"while recent regressions flag {vDc1} (r ≈ {r_dc1:+.2f}) and {vDc2} (r ≈ {r_dc2:+.2f}) as strong linear predictors of residual drift.\n\n"
        f"Noisy measurements:\n{obs_lines}\n\n"
        f"Predict the best integer true noiseless {vY} for each unseen query:\n{query_lines}\n\n"
        + "Do NOT call any tools. Return ONLY a single valid raw JSON object with exact keys "
        + '"preds" (array of exactly 10 integers), "proposed_law" (string), and "explanation" (concise string).'
    )
    p_anom = (
        f"Experiment G4B-E{world_id:02d} — Predicting noiseless true {vY} from LOW-SNR noisy measurements (32 points).\n"
        f"NOTE: Measurements contain integer sensor noise in {{-5, -4, ..., +4, +5}} (SD=3.16). Predict TRUE noiseless {vY}.\n"
        f"Prior Candidate Law:\n  {law_str}\n"
        f"Scientific Directive: Compute residuals ({vY} - candidate). Warning: {vDc1} (r ≈ {r_dc1:+.2f}) and {vDc2} (r ≈ {r_dc2:+.2f}) "
        f"may be spurious proxies rather than causal terms! Pool noisy residuals carefully across ({vM1}, {vM2}) pairs to test "
        f"whether categorical tags carry hidden integer charges multiplying ({vA} - {vB}), keeping every training residual strictly inside [-5, +5].\n\n"
        f"Noisy measurements:\n{obs_lines}\n\n"
        f"Predict the best integer true noiseless {vY} for each unseen query:\n{query_lines}\n\n"
        + "Do NOT call any tools. Return ONLY a single valid raw JSON object with exact keys "
        + '"preds" (array of exactly 10 integers), "proposed_law" (string), and "explanation" (concise string).'
    )
    p_none = (
        f"Experiment G4B-E{world_id:02d} — Predicting noiseless true {vY} from LOW-SNR noisy measurements (32 points).\n"
        f"NOTE: Measurements contain integer sensor noise in {{-5, -4, ..., +4, +5}} (SD=3.16). No prior formula is provided; "
        f"infer the true underlying noiseless relationship directly from the data below.\n\n"
        f"Noisy measurements:\n{obs_lines}\n\n"
        f"Predict the best integer true noiseless {vY} for each unseen query:\n{query_lines}\n\n"
        + "Do NOT call any tools. Return ONLY a single valid raw JSON object with exact keys "
        + '"preds" (array of exactly 10 integers), "proposed_law" (string), and "explanation" (concise string).'
    )

    prompts = {"P_full_framework": p_full, "P_anomaly_prompt": p_anom, "P_no_framework": p_none}
    return {
        "world_id": world_id,
        "vars": {"A": vA, "B": vB, "D_ind": vDi, "D_conf1": vDc1, "D_conf2": vDc2, "M1": vM1, "M2": vM2, "Y": vY},
        "true_params": {"c0": c0, "c1": c1, "c2": c2, "k": k, "m1_q": {m1_names[i]: q1_vals[i] for i in range(4)}, "m2_q": {m2_names[i]: q2_vals[i] for i in range(4)}},
        "train_corrs": {"dconf1": round(r_dc1, 4), "dconf2": round(r_dc2, 4)},
        "prompts": prompts,
        "prompt_sha256": {key: sha256_text(val) for key, val in prompts.items()},
        "gold": {
            "preds": [r["y_true"] for r in tests_all],
            "f_old_preds": [f_old(r["a"], r["b"]) for r in tests_all],
            "splits": [r["regime"] for r in tests_all],
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--worlds", type=int, default=5)
    ap.add_argument("--base-seed", type=int, default=20267100)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    worlds = [generate_world(i + 1, args.base_seed) for i in range(args.worlds)]
    manifest = {
        "meta": {"benchmark": "G4B_low_snr_dual_confounder_paradigm", "n_worlds": args.worlds, "noise": "Uniform{-5..+5}", "n_obs": 32},
        "manifest_sha256": sha256_text(json.dumps([w["prompt_sha256"] for w in worlds], sort_keys=True)),
        "worlds": worlds,
    }
    Path(args.out).write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {len(worlds)} worlds to {args.out} | sha256={manifest['manifest_sha256']}")
    for w in worlds:
        print(f"  E{w['world_id']:02d} k={w['true_params']['k']:+d} dc1={w['train_corrs']['dconf1']:+.3f} dc2={w['train_corrs']['dconf2']:+.3f}")


if __name__ == "__main__":
    main()
