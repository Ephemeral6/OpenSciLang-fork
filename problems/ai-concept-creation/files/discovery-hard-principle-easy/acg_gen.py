#!/usr/bin/env python3
"""Asymmetric-Complexity Concept Generator (ACG) for Study G5 (discovery-hard-principle-easy).

Generates 6 pre-sealed worlds across 3 low-execution-cost, discovery-hard cognitive concept families:
  - Family A (CondReg-S3, W01-W02, 6-class, chance=1/6):
      State = permutation of (0,1,2) initialized to (0,1,2). 4 nonce operators over length 5-6,
      including 2 state-conditioned non-abelian swaps/rotations.
  - Family B (Pivot-Jump-Rel, W03-W04, 4-class, chance=1/4):
      6 cyclic slots (Tag in {A,B,C,D}, distinct Num in {1..9}). Rank-pivot + cyclic jump +
      neighbor-order conditional mirror flip.
  - Family C (Gauge-Ledger, W05-W06, 5-class, chance=1/5):
      Length-8 sequences over 4 nonce tokens updating (Score=0, Polarity=+1) with odd-parity-gated
      polarity flip and sign-conditional negation/step, read out mod 5.

For every world, creates 4 strictly paired conditions sharing the exact 32 training examples and
10 held-out test queries:
  - C0_discover_only
  - C1_ontology_scaffold (representation family only, no token/parameter mapping)
  - C2_principle_taught (explicit 2-3 sentence principle + exact token/label legend)
  - C3_near_miss_principle (plausible flawed principle matching 24-28/32 train rows, 4-8 decisive conflicts)

Also verifies programmatically that simple surface baselines fail (<= 40% on test queries).
"""

from __future__ import annotations

import collections
import hashlib
import itertools
import json
import pathlib
import random
from typing import Dict, List, Tuple

SCRATCH = pathlib.Path(__file__).resolve().parent
OUT_PATH = SCRATCH / "g5_acg_manifest_6w.json"

CONSONANTS = "BDFGHJKLMNPQRSTVWXZ"
VOWELS = "AEIOU"


def fresh_nonce_pool(rng: random.Random, n: int, avoid: set[str] | None = None) -> List[str]:
    avoid = avoid or set()
    used = set(avoid)
    out = []
    while len(out) < n:
        tok = rng.choice(CONSONANTS) + rng.choice(VOWELS) + rng.choice(CONSONANTS)
        if tok not in used:
            used.add(tok)
            out.append(tok)
    return out


def sha256_str(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


# ==============================================================================
# Family A: CondReg-S3 (3-slot non-abelian conditional register)
# ==============================================================================
S3_STATES = list(itertools.permutations([0, 1, 2]))


def apply_s3_op(st: Tuple[int, int, int], op: int, k1: int, k2: int, flawed: bool = False) -> Tuple[int, int, int]:
    a, b, c = st
    if op == 0:  # swap (0,1)
        return (b, a, c)
    elif op == 1:  # rotate left
        return (b, c, a)
    elif op == 2:  # conditional swap
        cond = (a == k1) if not flawed else (a != k1)
        return (a, c, b) if cond else (c, b, a)
    elif op == 3:  # conditional move
        if c == k2:
            return (c, a, b)  # rotate right
        else:
            return (b, a, c)  # swap (0,1)
    raise ValueError(op)


def eval_s3(seq: List[int], k1: int, k2: int, flawed: bool = False) -> int:
    st = (0, 1, 2)
    for op in seq:
        st = apply_s3_op(st, op, k1, k2, flawed=flawed)
    return S3_STATES.index(st)


def bow_nb_acc(train_x: List[List[int]], train_y: List[int], test_x: List[List[int]], test_y: List[int], n_cls: int, vocab_sz: int) -> float:
    cls_cnt = collections.Counter(train_y)
    tok_cnt = [collections.Counter() for _ in range(n_cls)]
    tot_tok = [0] * n_cls
    for x, y in zip(train_x, train_y):
        for t in x:
            tok_cnt[y][t] += 1
            tot_tok[y] += 1
    ok = 0
    for x, y in zip(test_x, test_y):
        best_c, best_sc = 0, -1e18
        for c in range(n_cls):
            import math
            sc = math.log((cls_cnt[c] + 1.0) / (len(train_y) + n_cls))
            for t in x:
                sc += math.log((tok_cnt[c][t] + 1.0) / (tot_tok[c] + vocab_sz))
            if sc > best_sc:
                best_sc, best_c = sc, c
        ok += int(best_c == y)
    return ok / len(test_y)


def last_tok_acc(train_x: List[List[int]], train_y: List[int], test_x: List[List[int]], test_y: List[int]) -> float:
    mp: Dict[int, collections.Counter] = collections.defaultdict(collections.Counter)
    for x, y in zip(train_x, train_y):
        mp[x[-1]][y] += 1
    maj = collections.Counter(train_y).most_common(1)[0][0]
    ok = 0
    for x, y in zip(test_x, test_y):
        pred = mp[x[-1]].most_common(1)[0][0] if mp[x[-1]] else maj
        ok += int(pred == y)
    return ok / len(test_y)


def make_condreg_world(world_id: int, seed: int) -> Dict:
    rng = random.Random(seed)
    k1 = 0 if world_id == 1 else 1
    k2 = 2 if world_id == 1 else 0
    toks = fresh_nonce_pool(rng, 4)
    labels = fresh_nonce_pool(rng, 6, avoid=set(toks))

    # Build a pool of unique length-5..6 sequences where true & flawed can be balanced
    def sample_seq(min_l: int, max_l: int) -> List[int]:
        L = rng.randint(min_l, max_l)
        return [rng.randrange(4) for _ in range(L)]

    for attempt in range(500):
        seen = set()
        agree_pool, diff_pool = [], []
        for _ in range(400):
            seq = tuple(sample_seq(5, 6))
            if seq in seen:
                continue
            seen.add(seq)
            yt = eval_s3(list(seq), k1, k2, flawed=False)
            yf = eval_s3(list(seq), k1, k2, flawed=True)
            if yt == yf:
                agree_pool.append((list(seq), yt, yf))
            else:
                diff_pool.append((list(seq), yt, yf))
        if len(agree_pool) < 35 or len(diff_pool) < 16:
            continue
        rng.shuffle(agree_pool)
        rng.shuffle(diff_pool)
        # Train: 26 agree + 6 disagree = 32 (flawed fits 26/32 = 81.25%, 6 decisive conflicts!)
        train = agree_pool[:26] + diff_pool[:6]
        rng.shuffle(train)
        # Test: 3 agree + 7 disagree = 10 (sharply distinguishes true from near-miss!)
        test = agree_pool[26:29] + diff_pool[6:13]
        rng.shuffle(test)

        train_x, train_y = [t[0] for t in train], [t[1] for t in train]
        test_x, test_y = [t[0] for t in test], [t[1] for t in test]
        maj = collections.Counter(train_y).most_common(1)[0][0]
        maj_acc = sum(1 for y in test_y if y == maj) / len(test_y)
        nb_acc = bow_nb_acc(train_x, train_y, test_x, test_y, 6, 4)
        lt_acc = last_tok_acc(train_x, train_y, test_x, test_y)
        n_distinct_cls = len(set(train_y))
        if n_distinct_cls == 6 and maj_acc <= 0.30 and nb_acc <= 0.40 and lt_acc <= 0.40:
            break
    else:
        raise RuntimeError(f"Failed to sample CondReg W{world_id}")

    fmt_seq = lambda seq: " ".join(toks[t] for t in seq)
    train_lines = "\n".join(f"  Ex {i+1:02d}: [{fmt_seq(x)}] -> {labels[y]}" for i, (x, y, _) in enumerate(train))
    test_lines = "\n".join(f"  Q{i+1:02d}: [{fmt_seq(x)}] -> ?" for i, (x, _, _) in enumerate(test))
    label_str = ", ".join(labels)
    tok_str = ", ".join(toks)
    state_map_str = ", ".join(f"({a},{b},{c})->{labels[i]}" for i, (a, b, c) in enumerate(S3_STATES))

    c0 = (
        f"World G5-W{world_id:02d} (Unknown Symbolic Sequence System).\n"
        f"Each input is a sequence of 5-6 tokens from {{{tok_str}}}; each output is one label from {{{label_str}}}.\n"
        f"Below are 32 exact noiseless examples.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{label_str}}}) for each unseen query:\n{test_lines}\n"
    )
    c1 = (
        f"World G5-W{world_id:02d} (Symbolic Sequence System With Representation Hint).\n"
        f"Ontology hint: Maintain a 3-slot register initialized to (0, 1, 2). Each token from {{{tok_str}}} applies a fixed "
        f"permutation or state-conditioned swap/rotation to the 3 slots, and the final permutation maps bijectively to {{{label_str}}}. "
        f"The exact token-to-operation and permutation-to-label mappings are not provided.\n"
        f"Below are 32 exact noiseless examples.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{label_str}}}) for each unseen query:\n{test_lines}\n"
    )
    true_rule = (
        f"Principle: Start with register state (pos0, pos1, pos2) = (0, 1, 2). Process tokens left-to-right:\n"
        f"  - {toks[0]}: swap pos0 and pos1.\n"
        f"  - {toks[1]}: rotate left ((a,b,c) -> (b,c,a)).\n"
        f"  - {toks[2]}: if pos0 == {k1}, swap pos1 and pos2; else swap pos0 and pos2.\n"
        f"  - {toks[3]}: if pos2 == {k2}, rotate right ((a,b,c) -> (c,a,b)); else swap pos0 and pos1.\n"
        f"Final state -> label: {state_map_str}."
    )
    c2 = (
        f"World G5-W{world_id:02d} (Symbolic Sequence System With Generating Principle).\n"
        f"{true_rule}\n"
        f"Below are 32 exact noiseless reference examples verifying this principle.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{label_str}}}) for each unseen query:\n{test_lines}\n"
    )
    flawed_rule = (
        f"Colleague's Proposed Principle (verify against the 32 noiseless examples — it may or may not be exact!):\n"
        f"Start with register state (pos0, pos1, pos2) = (0, 1, 2). Process tokens left-to-right:\n"
        f"  - {toks[0]}: swap pos0 and pos1.\n"
        f"  - {toks[1]}: rotate left ((a,b,c) -> (b,c,a)).\n"
        f"  - {toks[2]}: if pos0 != {k1}, swap pos1 and pos2; else swap pos0 and pos2.\n"
        f"  - {toks[3]}: if pos2 == {k2}, rotate right ((a,b,c) -> (c,a,b)); else swap pos0 and pos1.\n"
        f"Final state -> label: {state_map_str}."
    )
    c3 = (
        f"World G5-W{world_id:02d} (Symbolic Sequence System With Proposed Principle).\n"
        f"{flawed_rule}\n"
        f"The 32 example outputs below are guaranteed noiseless ground truth.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{label_str}}}) for each unseen query:\n{test_lines}\n"
    )
    prompts = {"C0_discover_only": c0, "C1_ontology_scaffold": c1, "C2_principle_taught": c2, "C3_near_miss_principle": c3}
    return {
        "world_id": world_id,
        "family": "CondReg-S3",
        "n_classes": 6,
        "chance": round(1.0 / 6.0, 4),
        "labels": labels,
        "params": {"k1": k1, "k2": k2, "toks": toks, "labels": labels},
        "baselines": {"majority_acc": round(maj_acc, 4), "bow_nb_acc": round(nb_acc, 4), "last_tok_acc": round(lt_acc, 4)},
        "c3_train_match": sum(1 for _, yt, yf in train if yt == yf),
        "c3_train_conflicts": sum(1 for _, yt, yf in train if yt != yf),
        "c3_test_conflicts": sum(1 for _, yt, yf in test if yt != yf),
        "gold": [labels[y] for _, y, _ in test],
        "flawed_gold": [labels[yf] for _, _, yf in test],
        "prompts": prompts,
        "prompt_sha256": {k: sha256_str(v) for k, v in prompts.items()},
    }


# ==============================================================================
# Family B: Pivot-Jump-Rel (6 cyclic slots, rank-pivot + jump + neighbor mirror)
# ==============================================================================
MIRROR = {"A": "B", "B": "A", "C": "D", "D": "C"}


def eval_pivot(slots: List[Tuple[str, int]], rank_mode: str, dir_sign: int, flawed: bool = False) -> str:
    # rank_mode: "2nd_max" or "2nd_min"
    nums = [n for _, n in slots]
    ordered = sorted(nums, reverse=(rank_mode == "2nd_max"))
    pivot_val = ordered[1]
    pivot = nums.index(pivot_val)
    target = (pivot + dir_sign * pivot_val) % 6
    tag = slots[target][0]
    left_n = nums[(target - 1) % 6]
    right_n = nums[(target + 1) % 6]
    if flawed:
        return tag  # omits conditional mirror flip!
    return tag if left_n > right_n else MIRROR[tag]


def make_pivot_world(world_id: int, seed: int) -> Dict:
    rng = random.Random(seed)
    rank_mode = "2nd_max" if world_id == 3 else "2nd_min"
    dir_sign = +1 if world_id == 3 else -1
    tags_base = ["A", "B", "C", "D"]
    # Map abstract A,B,C,D to fresh nonce tags per world
    tag_toks = fresh_nonce_pool(rng, 4)
    tmap = dict(zip(tags_base, tag_toks))

    def sample_ex() -> Tuple[List[Tuple[str, int]], str, str]:
        nums = rng.sample(range(1, 10), 6)
        tags = [rng.choice(tags_base) for _ in range(6)]
        slots = list(zip(tags, nums))
        return slots, eval_pivot(slots, rank_mode, dir_sign, False), eval_pivot(slots, rank_mode, dir_sign, True)

    for attempt in range(500):
        agree_pool, diff_pool = [], []
        for _ in range(260):
            s, yt, yf = sample_ex()
            if yt == yf:
                agree_pool.append((s, yt, yf))
            else:
                diff_pool.append((s, yt, yf))
        if len(agree_pool) < 32 or len(diff_pool) < 16:
            continue
        rng.shuffle(agree_pool)
        rng.shuffle(diff_pool)
        # Train: 26 agree + 6 disagree = 32 (flawed fits 26/32 = 81.25%, 6 decisive conflicts!)
        train = agree_pool[:26] + diff_pool[:6]
        rng.shuffle(train)
        # Test: 3 agree + 7 disagree = 10
        test = agree_pool[26:29] + diff_pool[6:13]
        rng.shuffle(test)

        # Surface baselines
        maj = collections.Counter(y for _, y, _ in train).most_common(1)[0][0]
        maj_acc = sum(1 for _, y, _ in test if y == maj) / len(test)
        slot_best = max(
            sum(1 for s, y, _ in test if s[idx][0] == y) / len(test) for idx in range(6)
        )
        max_slot_acc = sum(1 for s, y, _ in test if max(s, key=lambda p: p[1])[0] == y) / len(test)
        min_slot_acc = sum(1 for s, y, _ in test if min(s, key=lambda p: p[1])[0] == y) / len(test)
        if maj_acc <= 0.30 and slot_best <= 0.40 and max_slot_acc <= 0.40 and min_slot_acc <= 0.40:
            break
    else:
        raise RuntimeError(f"Failed to sample Pivot W{world_id}")

    fmt = lambda slots: " ".join(f"{i}:({tmap[t]},{n})" for i, (t, n) in enumerate(slots))
    train_lines = "\n".join(f"  Ex {i+1:02d}: {fmt(s)} -> {tmap[y]}" for i, (s, y, _) in enumerate(train))
    test_lines = "\n".join(f"  Q{i+1:02d}: {fmt(s)} -> ?" for i, (s, _, _) in enumerate(test))
    lab_str = ", ".join(tag_toks)
    rank_desc = "2nd-largest" if rank_mode == "2nd_max" else "2nd-smallest"
    dir_desc = "forward (+ Num[pivot])" if dir_sign == 1 else "backward (- Num[pivot])"
    mirror_desc = f"{tmap['A']}<->{tmap['B']}, {tmap['C']}<->{tmap['D']}"

    c0 = (
        f"World G5-W{world_id:02d} (Unknown Relational Slot System).\n"
        f"Each input lists 6 slots indexed 0..5, each holding (Tag, Num) with Tag in {{{lab_str}}} and distinct integers Num in 1..9.\n"
        f"Output is a single Tag from {{{lab_str}}}. Below are 32 exact noiseless examples.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output Tag (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    c1 = (
        f"World G5-W{world_id:02d} (Relational Slot System With Representation Hint).\n"
        f"Ontology hint: Select a pivot slot based on the rank order of Num across the 6 slots, jump cyclically around the "
        f"ring mod 6 by the pivot's Num value (forward or backward) to reach a target slot, and output either that target's Tag "
        f"or a fixed paired mirror Tag depending on a comparison of the target's two cyclic neighbors. Exact rank, direction, and pairing are omitted.\n"
        f"Below are 32 exact noiseless examples.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output Tag (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    true_rule = (
        f"Principle: (1) Find the pivot slot p whose Num is the {rank_desc} among all 6 slots. "
        f"(2) Compute target t = (p {'+' if dir_sign==1 else '-'} Num[p]) mod 6 ({dir_desc} around the 6-slot ring). "
        f"(3) Compare t's cyclic neighbors: if Num[(t-1) mod 6] > Num[(t+1) mod 6], output Tag[t]; otherwise output Mirror(Tag[t]) where {mirror_desc}."
    )
    c2 = (
        f"World G5-W{world_id:02d} (Relational Slot System With Generating Principle).\n"
        f"{true_rule}\n"
        f"Below are 32 exact noiseless reference examples verifying this principle.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output Tag (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    flawed_rule = (
        f"Colleague's Proposed Principle (verify against the 32 noiseless examples — it may or may not be exact!):\n"
        f"(1) Find the pivot slot p whose Num is the {rank_desc} among all 6 slots. "
        f"(2) Compute target t = (p {'+' if dir_sign==1 else '-'} Num[p]) mod 6 ({dir_desc} around the 6-slot ring). "
        f"(3) Directly output Tag[t] (no neighbor adjustment)."
    )
    c3 = (
        f"World G5-W{world_id:02d} (Relational Slot System With Proposed Principle).\n"
        f"{flawed_rule}\n"
        f"The 32 example outputs below are guaranteed noiseless ground truth.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output Tag (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    prompts = {"C0_discover_only": c0, "C1_ontology_scaffold": c1, "C2_principle_taught": c2, "C3_near_miss_principle": c3}
    return {
        "world_id": world_id,
        "family": "Pivot-Jump-Rel",
        "n_classes": 4,
        "chance": 0.25,
        "labels": tag_toks,
        "params": {"rank_mode": rank_mode, "dir_sign": dir_sign, "tmap": tmap},
        "baselines": {
            "majority_acc": round(maj_acc, 4),
            "best_single_slot_acc": round(slot_best, 4),
            "max_slot_acc": round(max_slot_acc, 4),
            "min_slot_acc": round(min_slot_acc, 4),
        },
        "c3_train_match": sum(1 for _, yt, yf in train if yt == yf),
        "c3_train_conflicts": sum(1 for _, yt, yf in train if yt != yf),
        "c3_test_conflicts": sum(1 for _, yt, yf in test if yt != yf),
        "gold": [tmap[y] for _, y, _ in test],
        "flawed_gold": [tmap[yf] for _, _, yf in test],
        "prompts": prompts,
        "prompt_sha256": {k: sha256_str(v) for k, v in prompts.items()},
    }


# ==============================================================================
# Family C: Gauge-Ledger (odd-parity-gated polarity flip + sign-cond neg mod 5)
# ==============================================================================
def eval_ledger(seq: List[int], step1: int, step2: int, step3: int, flawed: bool = False) -> int:
    score, pol = 0, 1
    for t in seq:
        if t == 0:
            score += pol * step1
        elif t == 1:
            score += pol * step2
        elif t == 2:
            if flawed or (score % 2 != 0):
                pol = -pol
        elif t == 3:
            if score > 0:
                score = -score
            else:
                score += pol * step3
    return score % 5


def make_ledger_world(world_id: int, seed: int) -> Dict:
    rng = random.Random(seed)
    step1, step2, step3 = (1, 2, 3) if world_id == 5 else (1, 3, 2)
    toks = fresh_nonce_pool(rng, 4)
    labels = fresh_nonce_pool(rng, 5, avoid=set(toks))

    for attempt in range(500):
        seen = set()
        agree_pool, diff_pool = [], []
        for _ in range(400):
            seq = tuple(rng.randrange(4) for _ in range(8))
            if seq in seen:
                continue
            seen.add(seq)
            yt = eval_ledger(list(seq), step1, step2, step3, False)
            yf = eval_ledger(list(seq), step1, step2, step3, True)
            if yt == yf:
                agree_pool.append((list(seq), yt, yf))
            else:
                diff_pool.append((list(seq), yt, yf))
        if len(agree_pool) < 35 or len(diff_pool) < 16:
            continue
        rng.shuffle(agree_pool)
        rng.shuffle(diff_pool)
        train = agree_pool[:26] + diff_pool[:6]
        rng.shuffle(train)
        test = agree_pool[26:29] + diff_pool[6:13]
        rng.shuffle(test)

        train_x, train_y = [t[0] for t in train], [t[1] for t in train]
        test_x, test_y = [t[0] for t in test], [t[1] for t in test]
        maj = collections.Counter(train_y).most_common(1)[0][0]
        maj_acc = sum(1 for y in test_y if y == maj) / len(test_y)
        nb_acc = bow_nb_acc(train_x, train_y, test_x, test_y, 5, 4)
        lt_acc = last_tok_acc(train_x, train_y, test_x, test_y)
        if len(set(train_y)) == 5 and maj_acc <= 0.30 and nb_acc <= 0.35 and lt_acc <= 0.35:
            break
    else:
        raise RuntimeError(f"Failed to sample Ledger W{world_id}")

    fmt_seq = lambda seq: " ".join(toks[t] for t in seq)
    train_lines = "\n".join(f"  Ex {i+1:02d}: [{fmt_seq(x)}] -> {labels[y]}" for i, (x, y, _) in enumerate(train))
    test_lines = "\n".join(f"  Q{i+1:02d}: [{fmt_seq(x)}] -> ?" for i, (x, _, _) in enumerate(test))
    tok_str = ", ".join(toks)
    lab_str = ", ".join(labels)
    res_map = ", ".join(f"{r}->{labels[r]}" for r in range(5))

    c0 = (
        f"World G5-W{world_id:02d} (Unknown Symbolic Program System).\n"
        f"Each input is a length-8 sequence of tokens from {{{tok_str}}}; each output is one label from {{{lab_str}}}.\n"
        f"Below are 32 exact noiseless examples.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    c1 = (
        f"World G5-W{world_id:02d} (Symbolic Program System With Representation Hint).\n"
        f"Ontology hint: Initialize (Score = 0, Polarity = +1). Process the 8 tokens left-to-right: two tokens add signed "
        f"integer steps scaled by Polarity, one token conditionally flips Polarity depending on Score's parity, and one token "
        f"either negates Score or adds a signed step depending on Score's sign. Final output is (Score mod 5) mapped bijectively "
        f"to {{{lab_str}}}. Exact token roles, step sizes, and label mapping are omitted.\n"
        f"Below are 32 exact noiseless examples.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    true_rule = (
        f"Principle: Start with (Score = 0, Polarity = +1). Process tokens left-to-right:\n"
        f"  - {toks[0]}: Score = Score + Polarity * {step1}.\n"
        f"  - {toks[1]}: Score = Score + Polarity * {step2}.\n"
        f"  - {toks[2]}: ONLY if Score is odd (Score mod 2 != 0), flip Polarity = -Polarity.\n"
        f"  - {toks[3]}: if Score > 0, negate Score = -Score; otherwise Score = Score + Polarity * {step3}.\n"
        f"At the end, compute r = Score mod 5 (in {{0,1,2,3,4}}, Euclidean non-negative remainder) and output: {res_map}."
    )
    c2 = (
        f"World G5-W{world_id:02d} (Symbolic Program System With Generating Principle).\n"
        f"{true_rule}\n"
        f"Below are 32 exact noiseless reference examples verifying this principle.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    flawed_rule = (
        f"Colleague's Proposed Principle (verify against the 32 noiseless examples — it may or may not be exact!):\n"
        f"Start with (Score = 0, Polarity = +1). Process tokens left-to-right:\n"
        f"  - {toks[0]}: Score = Score + Polarity * {step1}.\n"
        f"  - {toks[1]}: Score = Score + Polarity * {step2}.\n"
        f"  - {toks[2]}: ALWAYS flip Polarity = -Polarity.\n"
        f"  - {toks[3]}: if Score > 0, negate Score = -Score; otherwise Score = Score + Polarity * {step3}.\n"
        f"At the end, compute r = Score mod 5 (in {{0,1,2,3,4}}, Euclidean non-negative remainder) and output: {res_map}."
    )
    c3 = (
        f"World G5-W{world_id:02d} (Symbolic Program System With Proposed Principle).\n"
        f"{flawed_rule}\n"
        f"The 32 example outputs below are guaranteed noiseless ground truth.\n\n"
        f"Examples:\n{train_lines}\n\n"
        f"Predict the exact output label (from {{{lab_str}}}) for each unseen query:\n{test_lines}\n"
    )
    prompts = {"C0_discover_only": c0, "C1_ontology_scaffold": c1, "C2_principle_taught": c2, "C3_near_miss_principle": c3}
    return {
        "world_id": world_id,
        "family": "Gauge-Ledger",
        "n_classes": 5,
        "chance": 0.2,
        "labels": labels,
        "params": {"step1": step1, "step2": step2, "step3": step3, "toks": toks, "labels": labels},
        "baselines": {"majority_acc": round(maj_acc, 4), "bow_nb_acc": round(nb_acc, 4), "last_tok_acc": round(lt_acc, 4)},
        "c3_train_match": sum(1 for _, yt, yf in train if yt == yf),
        "c3_train_conflicts": sum(1 for _, yt, yf in train if yt != yf),
        "c3_test_conflicts": sum(1 for _, yt, yf in test if yt != yf),
        "gold": [labels[y] for _, y, _ in test],
        "flawed_gold": [labels[yf] for _, _, yf in test],
        "prompts": prompts,
        "prompt_sha256": {k: sha256_str(v) for k, v in prompts.items()},
    }


def main() -> None:
    worlds = [
        make_condreg_world(1, 2026122901),
        make_condreg_world(2, 2026122902),
        make_pivot_world(3, 2026122903),
        make_pivot_world(4, 2026122904),
        make_ledger_world(5, 2026122905),
        make_ledger_world(6, 2026122906),
    ]
    manifest = {
        "study": "G5-discovery-hard-principle-easy",
        "n_worlds": len(worlds),
        "families": ["CondReg-S3", "Pivot-Jump-Rel", "Gauge-Ledger"],
        "conditions": ["C0_discover_only", "C1_ontology_scaffold", "C2_principle_taught", "C3_near_miss_principle"],
        "worlds": worlds,
    }
    raw = json.dumps(manifest, ensure_ascii=False, indent=2)
    OUT_PATH.write_text(raw, encoding="utf-8")
    digest = sha256_str(raw)
    print(f"Wrote {OUT_PATH.name} ({len(raw)} bytes) sha256={digest}")
    for w in worlds:
        print(f"  W{w['world_id']:02d} {w['family']:15s} n_cls={w['n_classes']} c3_match={w['c3_train_match']}/32 conflicts_te={w['c3_test_conflicts']}/10 baselines={w['baselines']}")


if __name__ == "__main__":
    main()
