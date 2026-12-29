#!/usr/bin/env python3
"""Programmatic identifiability audit for all 6 worlds of Study G5 (g5_acg_manifest_6w.json).

Checks whether the true generating rule is uniquely identified among the structured hypothesis
space of each family (modulo label/token permutation fixed in the ontology) using the 32 training rows.
"""

from __future__ import annotations

import itertools
import json
import pathlib
import re
import sys

SCRATCH = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(SCRATCH))
import acg_gen as gen

MANIFEST = SCRATCH / "g5_acg_manifest_6w.json"
OUT = SCRATCH / "g5_identifiability.json"


def parse_examples_seq(prompt: str, toks: list[str], labels: list[str]):
    tmap = {t: i for i, t in enumerate(toks)}
    lmap = {l: i for i, l in enumerate(labels)}
    ex = []
    for m in re.finditer(r"Ex \d+:\s*\[([^\]]+)\]\s*->\s*([A-Z]{3})", prompt):
        seq = [tmap[x] for x in m.group(1).strip().split()]
        y = lmap[m.group(2)]
        ex.append((seq, y))
    return ex


def parse_examples_pivot(prompt: str, tmap_inv: dict[str, str]):
    ex = []
    for m in re.finditer(r"Ex \d+:\s*(.+?)\s*->\s*([A-Z]{3})", prompt):
        slots = [(tmap_inv[tag], int(num)) for _, tag, num in re.findall(r"(\d+):\(([A-Z]{3}),(\d+)\)", m.group(1))]
        ex.append((slots, tmap_inv[m.group(2)]))
    return ex


def audit_condreg(w: dict) -> dict:
    toks, labels = w["params"]["toks"], w["params"]["labels"]
    k1_t, k2_t = w["params"]["k1"], w["params"]["k2"]
    ex = parse_examples_seq(w["prompts"]["C0_discover_only"], toks, labels)
    assert len(ex) == 32
    # Check all (k1 in {0,1,2}, k2 in {0,1,2}, cond2_neg in {False, True}) -> 18 parameter hypotheses
    matches = []
    for k1 in range(3):
        for k2 in range(3):
            for fl in (False, True):
                ok = True
                for seq, y in ex:
                    if gen.eval_s3(seq, k1, k2, flawed=fl) != y:
                        ok = False
                        break
                if ok:
                    matches.append({"k1": k1, "k2": k2, "cond2_neg": fl})
    # Also check all 4! token-role permutations with true (k1, k2, False)
    perm_matches = []
    for p in itertools.permutations(range(4)):
        ok = True
        for seq, y in ex:
            pseq = [p[t] for t in seq]
            if gen.eval_s3(pseq, k1_t, k2_t, flawed=False) != y:
                ok = False
                break
        if ok:
            perm_matches.append(list(p))
    return {
        "world_id": w["world_id"], "family": w["family"], "n_train": len(ex),
        "param_space_size": 18, "param_matches": matches,
        "param_unique": len(matches) == 1,
        "token_perm_space_size": 24, "token_perm_matches": perm_matches,
        "token_perm_unique": len(perm_matches) == 1,
    }


def audit_pivot(w: dict) -> dict:
    tmap = w["params"]["tmap"]
    tmap_inv = {v: k for k, v in tmap.items()}
    ex = parse_examples_pivot(w["prompts"]["C0_discover_only"], tmap_inv)
    assert len(ex) == 32
    rank_modes = ["max", "2nd_max", "min", "2nd_min"]
    matches = []
    for rm in rank_modes:
        for ds in (+1, -1):
            for fl in (False, True):
                ok = True
                for slots, y in ex:
                    nums = [n for _, n in slots]
                    if rm == "max":
                        pval = max(nums)
                    elif rm == "2nd_max":
                        pval = sorted(nums, reverse=True)[1]
                    elif rm == "min":
                        pval = min(nums)
                    else:
                        pval = sorted(nums)[1]
                    pv = nums.index(pval)
                    t = (pv + ds * pval) % 6
                    tag = slots[t][0]
                    pred = tag if fl else (tag if nums[(t - 1) % 6] > nums[(t + 1) % 6] else gen.MIRROR[tag])
                    if pred != y:
                        ok = False
                        break
                if ok:
                    matches.append({"rank_mode": rm, "dir_sign": ds, "omit_mirror": fl})
    return {
        "world_id": w["world_id"], "family": w["family"], "n_train": len(ex),
        "param_space_size": 16, "param_matches": matches,
        "param_unique": len(matches) == 1,
    }


def audit_ledger(w: dict) -> dict:
    toks, labels = w["params"]["toks"], w["params"]["labels"]
    s1_t, s2_t, s3_t = w["params"]["step1"], w["params"]["step2"], w["params"]["step3"]
    ex = parse_examples_seq(w["prompts"]["C0_discover_only"], toks, labels)
    assert len(ex) == 32
    matches = []
    for s1 in range(1, 5):
        for s2 in range(1, 5):
            for s3 in range(1, 5):
                for fl in (False, True):
                    ok = True
                    for seq, y in ex:
                        if gen.eval_ledger(seq, s1, s2, s3, flawed=fl) != y:
                            ok = False
                            break
                    if ok:
                        matches.append({"step1": s1, "step2": s2, "step3": s3, "uncond_flip": fl})
    perm_matches = []
    for p in itertools.permutations(range(4)):
        ok = True
        for seq, y in ex:
            pseq = [p[t] for t in seq]
            if gen.eval_ledger(pseq, s1_t, s2_t, s3_t, flawed=False) != y:
                ok = False
                break
        if ok:
            perm_matches.append(list(p))
    return {
        "world_id": w["world_id"], "family": w["family"], "n_train": len(ex),
        "param_space_size": 128, "param_matches": matches,
        "param_unique": len(matches) == 1,
        "token_perm_space_size": 24, "token_perm_matches": perm_matches,
        "token_perm_unique": len(perm_matches) == 1,
    }


def main() -> None:
    m = json.loads(MANIFEST.read_text(encoding="utf-8"))
    results = []
    for w in m["worlds"]:
        if w["family"] == "CondReg-S3":
            r = audit_condreg(w)
        elif w["family"] == "Pivot-Jump-Rel":
            r = audit_pivot(w)
        else:
            r = audit_ledger(w)
        results.append(r)
        print(f"W{r['world_id']:02d} {r['family']:15s}: param_unique={r['param_unique']} matches={r['param_matches']} perm_unique={r.get('token_perm_unique')}")
    OUT.write_text(json.dumps(results, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
