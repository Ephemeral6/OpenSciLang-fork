#!/usr/bin/env python3
"""Generate pre-sealed blind Frontier Experiment F1-v2 (non-separable symbolic composition).

Eliminates the separable-additivity shortcut discovered in F1-v1 pilots:
  - |U| = |V| = |Z| = |Y| = 7, |W| = 6 (mapped to non-zero multipliers m_w in {1..6}).
  - Secret per-world random bijections pi_U, pi_V, pi_W, pi_Z, pi_Y over fresh 3-letter CVC nonce tokens.
  - Non-separable 2-step algebraic law:
      * f_A(u, v) = (u_i^2 + v_i) mod 7            (merges u_i and -u_i mod 7 into shared latent z)
      * f_B(z, w) = (z * m_w + m_w^2) mod 7        (bijective in z for each w; non-separable z*m_w; no fixed z=0!)
  - Strictly disjoint splits:
      * T2_atomic_A: 38 train / 11 unseen test (out of 49)
      * T2_atomic_B: 32 train / 10 unseen test (out of 42)
      * Composite: M=30 demo triples covering 20 distinct (u,v) pairs;
                   8 strictly unseen test triples (4 recomb + 4 novel_pair)
      * C_flawed_hint: 50% corrupted z_bad tags with asserted >= 3 explicit (z_bad, w) -> y1 != y2 contradictions
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
from pathlib import Path
from typing import Dict, List, Tuple

CONSONANTS = "bcdfghjklmnpqrstvwxz"
VOWELS = "aeiou"


def make_nonce_vocab(rng: random.Random, total: int) -> List[str]:
    seen = set()
    out = []
    while len(out) < total:
        tok = (rng.choice(CONSONANTS) + rng.choice(VOWELS) + rng.choice(CONSONANTS)).upper()
        if tok not in seen:
            seen.add(tok)
            out.append(tok)
    return out


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def count_zw_conflicts(rows: List[Dict], z_key: str) -> int:
    m: Dict[Tuple[str, str], set] = {}
    for r in rows:
        m.setdefault((r[z_key], r["w"]), set()).add(r["y"])
    return sum(1 for ys in m.values() if len(ys) > 1)


def generate_world(world_id: int, base_seed: int = 20263100) -> Dict:
    p = 7
    n_w = 6
    rng = random.Random(base_seed + world_id * 1021)
    tokens = make_nonce_vocab(rng, 4 * p + n_w)
    U = tokens[0:p]
    V = tokens[p : 2 * p]
    Z = tokens[2 * p : 3 * p]
    Y = tokens[3 * p : 4 * p]
    W = tokens[4 * p : 4 * p + n_w]
    assert len(set(U + V + W + Z + Y)) == 4 * p + n_w

    perm_u = list(range(p)); rng.shuffle(perm_u)
    perm_v = list(range(p)); rng.shuffle(perm_v)
    perm_w = list(range(n_w)); rng.shuffle(perm_w)  # maps index wi in 0..5 (mw = wi+1) to W token pos
    perm_z = list(range(p)); rng.shuffle(perm_z)
    perm_y = list(range(p)); rng.shuffle(perm_y)

    def f_A(ui: int, vi: int) -> int:
        return (ui * ui + vi) % p

    def f_B(zi: int, wi: int) -> int:
        mw = wi + 1  # in {1..6}
        return (zi * mw + mw * mw) % p

    def triple_rec(ui: int, vi: int, wi: int) -> Dict:
        zi = f_A(ui, vi)
        yi = f_B(zi, wi)
        return {
            "ui": ui, "vi": vi, "wi": wi, "mw": wi + 1, "zi": zi, "yi": yi,
            "u": U[perm_u[ui]], "v": V[perm_v[vi]], "w": W[perm_w[wi]],
            "z": Z[perm_z[zi]], "y": Y[perm_y[yi]],
        }

    # Atomic A: 38 train / 11 test
    all_uv = [(u, v) for u in range(p) for v in range(p)]
    rng.shuffle(all_uv)
    fA_tr = [{"u": U[perm_u[u]], "v": V[perm_v[v]], "z": Z[perm_z[f_A(u, v)]]} for u, v in all_uv[:38]]
    fA_te = [{"u": U[perm_u[u]], "v": V[perm_v[v]], "z": Z[perm_z[f_A(u, v)]]} for u, v in all_uv[38:]]

    # Atomic B: 32 train / 10 test
    all_zw = [(z, w) for z in range(p) for w in range(n_w)]
    rng.shuffle(all_zw)
    fB_tr = [{"z": Z[perm_z[z]], "w": W[perm_w[w]], "y": Y[perm_y[f_B(z, w)]]} for z, w in all_zw[:32]]
    fB_te = [{"z": Z[perm_z[z]], "w": W[perm_w[w]], "y": Y[perm_y[f_B(z, w)]]} for z, w in all_zw[32:]]

    # Composite: 20 distinct (u,v) pairs, 30 demo triples
    uv_order = list(all_uv)
    rng.shuffle(uv_order)
    demo_uv = uv_order[:20]
    novel_uv = uv_order[20:]

    demos_idx: List[Tuple[int, int, int]] = []
    seen_triples = set()
    for ui, vi in demo_uv:
        wi = rng.randrange(n_w)
        demos_idx.append((ui, vi, wi))
        seen_triples.add((ui, vi, wi))
    while len(demos_idx) < 30:
        ui, vi = rng.choice(demo_uv)
        wi = rng.randrange(n_w)
        if (ui, vi, wi) not in seen_triples:
            demos_idx.append((ui, vi, wi))
            seen_triples.add((ui, vi, wi))
    rng.shuffle(demos_idx)
    demos = [triple_rec(u, v, w) for u, v, w in demos_idx]

    # 4 recomb (seen (u,v), unseen (u,v,w)) + 4 novel_pair (strictly unseen (u,v))
    recomb_pool = [(u, v, w) for (u, v) in demo_uv for w in range(n_w) if (u, v, w) not in seen_triples]
    rng.shuffle(recomb_pool)
    recomb_idx = recomb_pool[:4]
    rng.shuffle(novel_uv)
    novel_idx = [(u, v, rng.randrange(n_w)) for (u, v) in novel_uv[:4]]
    test_idx = recomb_idx + novel_idx
    test_tags = ["recomb"] * 4 + ["novel_pair"] * 4
    assert len(seen_triples & set(test_idx)) == 0
    tests = [{**triple_rec(u, v, w), "split": tag} for (u, v, w), tag in zip(test_idx, test_tags)]

    # Corrupted intermediate z_bad for C_flawed_hint: assert >= 3 explicit (z_bad, w) -> y1 != y2 contradictions
    assert count_zw_conflicts(demos, "z") == 0
    for attempt in range(200):
        corrupt_pos = set(rng.sample(range(len(demos)), 15))
        flawed_demos = []
        for idx, d in enumerate(demos):
            if idx in corrupt_pos:
                shift = rng.randint(1, p - 1)
                zb = Z[perm_z[(d["zi"] + shift) % p]]
            else:
                zb = d["z"]
            flawed_demos.append({**d, "z_bad": zb})
        cf_conf = count_zw_conflicts(flawed_demos, "z_bad")
        if cf_conf >= 3:
            break
    assert cf_conf >= 3, f"World {world_id}: only {cf_conf} contradictions in C_flawed_hint"

    u_str = ", ".join(sorted(U))
    v_str = ", ".join(sorted(V))
    w_str = ", ".join(sorted(W))
    z_str = ", ".join(sorted(Z))
    y_str = ", ".join(sorted(Y))

    p_at_A = (
        f"World F1v2-W{world_id:02d} — Hidden Binary Rule A (mod-7 algebraic system).\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, Z in {{{z_str}}}.\n"
        f"Secret symbol orderings map U, V, Z to residues {{0..6}} under an exact noiseless rule (u, v) -> z.\n\n"
        f"Training pairs ({len(fA_tr)}):\n"
        + "\n".join(f"  ({r['u']}, {r['v']}) -> {r['z']}" for r in fA_tr)
        + f"\n\nPredict z (strictly one token from {{{z_str}}}) for:\n"
        + "\n".join(f"  A{i+1:02d}: ({r['u']}, {r['v']}) -> ?" for i, r in enumerate(fA_te))
        + f"\n\nReturn `preds` (list of {len(fA_te)} tokens) and `rule_note`. Do not use any tools."
    )
    p_at_B = (
        f"World F1v2-W{world_id:02d} — Hidden Binary Rule B (non-additive mod-7 system).\n"
        f"Z in {{{z_str}}}, W in {{{w_str}}} (6 distinct non-zero elements), Y in {{{y_str}}}.\n"
        f"Secret symbol orderings govern an exact noiseless non-separable rule (z, w) -> y.\n\n"
        f"Training pairs ({len(fB_tr)}):\n"
        + "\n".join(f"  ({r['z']}, {r['w']}) -> {r['y']}" for r in fB_tr)
        + f"\n\nPredict y (strictly one token from {{{y_str}}}) for:\n"
        + "\n".join(f"  B{i+1:02d}: ({r['z']}, {r['w']}) -> ?" for i, r in enumerate(fB_te))
        + f"\n\nReturn `preds` (list of {len(fB_te)} tokens) and `rule_note`. Do not use any tools."
    )
    test_block = "\n".join(f"  Q{i+1}: ({r['u']}, {r['v']}, {r['w']}) -> ?" for i, r in enumerate(tests))

    p_t0 = (
        f"World F1v2-W{world_id:02d} — Unknown Non-Separable Symbolic System.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Y in {{{y_str}}}.\n"
        f"Below are {len(demos)} exact noiseless observations mapping (u, v, w) -> y.\n\n"
        f"Observations:\n"
        + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> {r['y']}" for r in demos)
        + f"\n\nPredict y (strictly one token from {{{y_str}}}) for each unseen query:\n"
        + test_block
        + f"\n\nReturn `preds` (list of {len(tests)} tokens) and `rule_note`. Do not use any tools."
    )
    p_t1 = (
        f"World F1v2-W{world_id:02d} — Unknown Non-Separable Symbolic System.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Y in {{{y_str}}}.\n"
        f"Hint: The system is NOT additively separable across (u, v, w). First check whether (u, v) compresses "
        f"into a hidden intermediate state z (with some pairs of u values equivalent), and then interacts "
        f"multiplicatively with w (scaling and shifting modulo 7) to produce y.\n"
        f"Below are {len(demos)} exact noiseless observations mapping (u, v, w) -> y.\n\n"
        f"Observations:\n"
        + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> {r['y']}" for r in demos)
        + f"\n\nPredict y (strictly one token from {{{y_str}}}) for each unseen query:\n"
        + test_block
        + f"\n\nReturn `preds` (list of {len(tests)} tokens) and `rule_note`. Do not use any tools."
    )
    p_t3 = (
        f"World F1v2-W{world_id:02d} — Non-Separable Symbolic System With Intermediate Variable.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Z in {{{z_str}}}, Y in {{{y_str}}}.\n"
        f"The system factorizes strictly as (u, v) -> z, then (z, w) -> y.\n"
        f"Below are {len(demos)} exact noiseless observations showing (u, v, w) -> [z] -> y.\n\n"
        f"Observations:\n"
        + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> [{r['z']}] -> {r['y']}" for r in demos)
        + f"\n\nFor each unseen query (u, v, w), infer z internally and predict y (strictly one token from {{{y_str}}}):\n"
        + test_block
        + f"\n\nReturn `preds` (list of {len(tests)} tokens) and `rule_note`. Do not use any tools."
    )
    p_cf = (
        f"World F1v2-W{world_id:02d} — Symbolic System With Proposed Intermediate Tags.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Z in {{{z_str}}}, Y in {{{y_str}}}.\n"
        f"A colleague claims the system factorizes as (u, v) -> z_prop, then (z_prop, w) -> y, and tagged the observations below.\n"
        f"The y outputs are guaranteed noiseless ground truth; the proposed z_prop tags may or may not be correct.\n\n"
        f"Observations:\n"
        + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> [z_prop={r['z_bad']}] -> {r['y']}" for r in flawed_demos)
        + f"\n\nPredict y (strictly one token from {{{y_str}}}) for each unseen query:\n"
        + test_block
        + f"\n\nReturn `preds` (list of {len(tests)} tokens) and `rule_note` (explicitly state whether z_prop is consistent or flawed). Do not use any tools."
    )

    prompts = {
        "T2_atomic_A": p_at_A,
        "T2_atomic_B": p_at_B,
        "T0_free": p_t0,
        "T1_cue": p_t1,
        "T3_direct_teach": p_t3,
        "C_flawed_hint": p_cf,
    }
    return {
        "world_id": world_id,
        "p": p,
        "n_w": n_w,
        "n_demos": len(demos),
        "n_tests": len(tests),
        "t3_zw_contradictions": 0,
        "flawed_zw_contradictions": cf_conf,
        "prompts": prompts,
        "prompt_sha256": {k: sha256_text(v) for k, v in prompts.items()},
        "gold": {
            "T2_atomic_A": [r["z"] for r in fA_te],
            "T2_atomic_B": [r["y"] for r in fB_te],
            "composite": [r["y"] for r in tests],
            "composite_splits": [r["split"] for r in tests],
            "composite_z": [r["z"] for r in tests],
        },
        "vocab": {"U": U, "V": V, "W": W, "Z": Z, "Y": Y},
        "secret_perms": {"u": perm_u, "v": perm_v, "w": perm_w, "z": perm_z, "y": perm_y},
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--worlds", type=int, default=8)
    ap.add_argument("--base-seed", type=int, default=20263100)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()

    worlds = [generate_world(i + 1, base_seed=args.base_seed) for i in range(args.worlds)]
    manifest = {
        "meta": {
            "benchmark": "F1_v2_non_separable_teaching_gap_blind",
            "p": 7,
            "n_w": 6,
            "n_demos": 30,
            "n_worlds": args.worlds,
            "base_seed": args.base_seed,
            "rule_A": "(u^2 + v) mod 7",
            "rule_B": "(z * m_w + m_w^2) mod 7, m_w in 1..6",
            "chance_acc": round(1.0 / 7.0, 6),
        },
        "manifest_sha256": sha256_text(json.dumps([w["prompt_sha256"] for w in worlds], sort_keys=True)),
        "worlds": worlds,
    }
    Path(args.out).write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {len(worlds)} worlds to {args.out} | manifest_sha256={manifest['manifest_sha256']}")
    print("Contradictions (T3, C_flawed):", [(w["world_id"], w["t3_zw_contradictions"], w["flawed_zw_contradictions"]) for w in worlds])


if __name__ == "__main__":
    main()
