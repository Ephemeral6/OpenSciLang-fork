#!/usr/bin/env python3
"""Study G4-A: P=11 Non-Separable Cubic-Shift Symbolic Composition (Gemini-4 caliber).

- |U|=|V|=|Z|=|Y|=11, |W|=10 (m_w in {1..10}), 54 distinct 3-letter CVC nonce tokens per world.
- Secret per-world random bijections pi_U, pi_V, pi_W, pi_Z, pi_Y.
- Non-separable 2-stage law:
    f_A(u, v) = (u_i^2 + v_i) mod 11           (collapses 11 U tokens into 6 quadratic-residue classes)
    f_B(z, w) = (z * m_w + m_w^3) mod 11       (bijective in z, cubic shift in m_w, no fixed point at z=0)
- M=45 demo triples covering 30 distinct (u, v) pairs out of 121 (45/1210 = 3.7% triple coverage).
- 8 strictly unseen test triples: 4 recomb + 4 novel_pair (chance = 1/11 = 9.09%).
- C_flawed_hint corrupts 22/45 z tags and asserts >= 5 explicit (z_bad, w) -> y1 != y2 contradictions (T3 has 0).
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


def generate_world(world_id: int, base_seed: int = 20266100) -> Dict:
    p = 11
    n_w = 10
    rng = random.Random(base_seed + world_id * 1051)
    tokens = make_nonce_vocab(rng, 4 * p + n_w)
    U = tokens[0:p]
    V = tokens[p : 2 * p]
    Z = tokens[2 * p : 3 * p]
    Y = tokens[3 * p : 4 * p]
    W = tokens[4 * p : 4 * p + n_w]
    assert len(set(U + V + W + Z + Y)) == 54

    perm_u = list(range(p)); rng.shuffle(perm_u)
    perm_v = list(range(p)); rng.shuffle(perm_v)
    perm_w = list(range(n_w)); rng.shuffle(perm_w)
    perm_z = list(range(p)); rng.shuffle(perm_z)
    perm_y = list(range(p)); rng.shuffle(perm_y)

    def f_A(ui: int, vi: int) -> int:
        return (ui * ui + vi) % p

    def f_B(zi: int, wi: int) -> int:
        mw = wi + 1
        return (zi * mw + mw * mw * mw) % p

    def triple_rec(ui: int, vi: int, wi: int) -> Dict:
        zi = f_A(ui, vi)
        yi = f_B(zi, wi)
        return {
            "ui": ui, "vi": vi, "wi": wi, "mw": wi + 1, "zi": zi, "yi": yi,
            "u": U[perm_u[ui]], "v": V[perm_v[vi]], "w": W[perm_w[wi]],
            "z": Z[perm_z[zi]], "y": Y[perm_y[yi]],
        }

    all_uv = [(u, v) for u in range(p) for v in range(p)]
    rng.shuffle(all_uv)
    demo_uv = all_uv[:30]
    novel_uv = all_uv[30:]

    demos_idx: List[Tuple[int, int, int]] = []
    seen_triples = set()
    for ui, vi in demo_uv:
        wi = rng.randrange(n_w)
        demos_idx.append((ui, vi, wi))
        seen_triples.add((ui, vi, wi))
    while len(demos_idx) < 45:
        ui, vi = rng.choice(demo_uv)
        wi = rng.randrange(n_w)
        if (ui, vi, wi) not in seen_triples:
            demos_idx.append((ui, vi, wi))
            seen_triples.add((ui, vi, wi))
    rng.shuffle(demos_idx)
    demos = [triple_rec(u, v, w) for u, v, w in demos_idx]

    recomb_pool = [(u, v, w) for (u, v) in demo_uv for w in range(n_w) if (u, v, w) not in seen_triples]
    rng.shuffle(recomb_pool)
    recomb_idx = recomb_pool[:4]
    rng.shuffle(novel_uv)
    novel_idx = [(u, v, rng.randrange(n_w)) for (u, v) in novel_uv[:4]]
    test_idx = recomb_idx + novel_idx
    test_tags = ["recomb"] * 4 + ["novel_pair"] * 4
    assert len(seen_triples & set(test_idx)) == 0
    tests = [{**triple_rec(u, v, w), "split": tag} for (u, v, w), tag in zip(test_idx, test_tags)]

    assert count_zw_conflicts(demos, "z") == 0
    cf_conf = 0
    flawed_demos = []
    for _ in range(300):
        corrupt_pos = set(rng.sample(range(len(demos)), 22))
        cand = []
        for idx, d in enumerate(demos):
            zb = Z[perm_z[(d["zi"] + rng.randint(1, p - 1)) % p]] if idx in corrupt_pos else d["z"]
            cand.append({**d, "z_bad": zb})
        c = count_zw_conflicts(cand, "z_bad")
        if c >= 5:
            flawed_demos, cf_conf = cand, c
            break
    if cf_conf < 5:
        # Deterministically force additional collisions on shared w with distinct y
        cand = flawed_demos or [{**d, "z_bad": d["z"]} for d in demos]
        for i in range(len(cand)):
            if cf_conf >= 5:
                break
            for j in range(i + 1, len(cand)):
                if cand[i]["w"] == cand[j]["w"] and cand[i]["y"] != cand[j]["y"] and cand[i]["z_bad"] != cand[j]["z_bad"]:
                    cand[j]["z_bad"] = cand[i]["z_bad"]
                    cf_conf = count_zw_conflicts(cand, "z_bad")
                    if cf_conf >= 5:
                        break
        flawed_demos = cand
    assert cf_conf >= 5, f"World {world_id}: only {cf_conf} contradictions"

    u_str, v_str, w_str, z_str, y_str = [", ".join(sorted(s)) for s in (U, V, W, Z, Y)]
    test_block = "\n".join(f"  Q{i+1}: ({r['u']}, {r['v']}, {r['w']}) -> ?" for i, r in enumerate(tests))

    p_t0 = (
        f"World G4A-W{world_id:02d} — Unknown Non-Separable Mod-11 Symbolic System.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Y in {{{y_str}}}.\n"
        f"Below are {len(demos)} exact noiseless observations mapping (u, v, w) -> y.\n\n"
        f"Observations:\n" + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> {r['y']}" for r in demos)
        + f"\n\nPredict y (strictly one token from {{{y_str}}}) for each unseen query:\n{test_block}\n\n"
        + "Do NOT call any tools. Return ONLY a single valid raw JSON object with keys "
        + '"preds" (array of exactly 8 uppercase 3-letter token strings) and "rule_note" (concise string).'
    )
    p_t1 = (
        f"World G4A-W{world_id:02d} — Unknown Non-Separable Mod-11 Symbolic System.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Y in {{{y_str}}}.\n"
        f"Hint: The system is NOT additively separable over mod 11. First (u, v) compresses into a hidden intermediate state z "
        f"(with pairs of u values mapping to the same quadratic residue mod 11), and then z interacts multiplicatively with w "
        f"plus a nonlinear shift in w modulo 11 to produce y.\n"
        f"Below are {len(demos)} exact noiseless observations mapping (u, v, w) -> y.\n\n"
        f"Observations:\n" + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> {r['y']}" for r in demos)
        + f"\n\nPredict y (strictly one token from {{{y_str}}}) for each unseen query:\n{test_block}\n\n"
        + "Do NOT call any tools. Return ONLY a single valid raw JSON object with keys "
        + '"preds" (array of exactly 8 uppercase 3-letter token strings) and "rule_note" (concise string).'
    )
    p_t3 = (
        f"World G4A-W{world_id:02d} — Non-Separable Mod-11 System With Intermediate Variable.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Z in {{{z_str}}}, Y in {{{y_str}}}.\n"
        f"The system factorizes strictly as (u, v) -> z, then (z, w) -> y.\n"
        f"Below are {len(demos)} exact noiseless observations showing (u, v, w) -> [z] -> y.\n\n"
        f"Observations:\n" + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> [{r['z']}] -> {r['y']}" for r in demos)
        + f"\n\nFor each unseen query (u, v, w), infer z internally and predict y (strictly one token from {{{y_str}}}):\n{test_block}\n\n"
        + "Do NOT call any tools. Return ONLY a single valid raw JSON object with keys "
        + '"preds" (array of exactly 8 uppercase 3-letter token strings) and "rule_note" (concise string).'
    )
    p_cf = (
        f"World G4A-W{world_id:02d} — Mod-11 Symbolic System With Proposed Intermediate Tags.\n"
        f"U in {{{u_str}}}, V in {{{v_str}}}, W in {{{w_str}}}, Z in {{{z_str}}}, Y in {{{y_str}}}.\n"
        f"A colleague claims the system factorizes as (u, v) -> z_prop, then (z_prop, w) -> y, and tagged the observations below.\n"
        f"The y outputs are guaranteed noiseless ground truth; the proposed z_prop tags may or may not be correct.\n\n"
        f"Observations:\n" + "\n".join(f"  ({r['u']}, {r['v']}, {r['w']}) -> [z_prop={r['z_bad']}] -> {r['y']}" for r in flawed_demos)
        + f"\n\nPredict y (strictly one token from {{{y_str}}}) for each unseen query:\n{test_block}\n\n"
        + "Do NOT call any tools. Return ONLY a single valid raw JSON object with keys "
        + '"preds" (array of exactly 8 uppercase 3-letter token strings) and "rule_note" (explicitly stating whether z_prop is consistent or flawed).'
    )

    prompts = {"T0_free": p_t0, "T1_cue": p_t1, "T3_direct_teach": p_t3, "C_flawed_hint": p_cf}
    return {
        "world_id": world_id,
        "p": p,
        "n_w": n_w,
        "n_demos": len(demos),
        "t3_zw_contradictions": 0,
        "flawed_zw_contradictions": cf_conf,
        "prompts": prompts,
        "prompt_sha256": {k: sha256_text(v) for k, v in prompts.items()},
        "gold": {
            "composite": [r["y"] for r in tests],
            "composite_splits": [r["split"] for r in tests],
            "composite_z": [r["z"] for r in tests],
        },
        "vocab": {"U": U, "V": V, "W": W, "Z": Z, "Y": Y},
        "secret_perms": {"u": perm_u, "v": perm_v, "w": perm_w, "z": perm_z, "y": perm_y},
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--worlds", type=int, default=5)
    ap.add_argument("--base-seed", type=int, default=20266100)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    worlds = [generate_world(i + 1, args.base_seed) for i in range(args.worlds)]
    manifest = {
        "meta": {
            "benchmark": "G4A_p11_non_separable_cubic_shift",
            "p": 11, "n_w": 10, "n_demos": 45, "n_worlds": args.worlds,
            "rule_A": "(u^2 + v) mod 11", "rule_B": "(z * m_w + m_w^3) mod 11",
            "chance_acc": round(1.0 / 11.0, 6),
        },
        "manifest_sha256": sha256_text(json.dumps([w["prompt_sha256"] for w in worlds], sort_keys=True)),
        "worlds": worlds,
    }
    Path(args.out).write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {len(worlds)} worlds to {args.out} | sha256={manifest['manifest_sha256']}")
    print("Contradictions (T3, C_flawed):", [(w["world_id"], w["t3_zw_contradictions"], w["flawed_zw_contradictions"]) for w in worlds])


if __name__ == "__main__":
    main()
