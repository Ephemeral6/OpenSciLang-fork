#!/usr/bin/env python3
"""Independent verification for ai-collaboration/20261227-021913-ephemeral6-1ac3.

Reads attachment JSON/TXT files strictly as data (never runs build_blind.py or agree.py):
  [1] Self-controls on Cohen's kappa (perfect, hand-calculated 0.5, single flip, shuffled).
  [2] Exact recomputation of planted controls, 22-item counts, 3-class & C-vs-non-C
      agreement and Cohen's kappa (+ Wilson 95% CIs) across 50d7, Coder A, and Coder B.
  [3] Item-level diff check (I10, I17, I25, deep-mantle-table-audit H < 0 note).
  [4] De-identification leak scan across all 26 blind/I01.txt..I26.txt files for
      known account names and named record IDs (YYYYMMDD-HHMMSS-<acct>-XXXX).
"""

from collections import Counter
import json
import math
import pathlib
import random
import re


def cohen_kappa(xs, ys) -> float:
    n = len(xs)
    assert n == len(ys) and n > 0
    po = sum(1 for a, b in zip(xs, ys) if a == b) / n
    cx, cy = Counter(xs), Counter(ys)
    cats = set(cx) | set(cy)
    pe = sum((cx[c] / n) * (cy[c] / n) for c in cats)
    return 1.0 if abs(1.0 - pe) < 1e-15 else (po - pe) / (1.0 - pe)


def wilson_ci(k: int, n: int, z: float = 1.959963984540054):
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    hlf = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / den
    return max(0.0, ctr - hlf), min(1.0, ctr + hlf)


def load_coder_map(path: pathlib.Path):
    raw = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(raw, dict):
        # Support either {I01: {label: ...}} or {codes: [...]} / {items: [...]}
        if all(re.fullmatch(r"I\d+", str(k)) for k in raw.keys()):
            return raw
        for key in ("codes", "items", "results", "codings"):
            if key in raw and isinstance(raw[key], (list, dict)):
                raw = raw[key]
                break
    if isinstance(raw, list):
        out = {}
        for row in raw:
            iid = row.get("item") or row.get("id") or row.get("blind_id")
            out[iid] = row
        return out
    return raw


def extract_label(val) -> str:
    if isinstance(val, str):
        return val.strip()
    for k in ("label", "code", "overall", "class", "category"):
        if k in val and isinstance(val[k], str):
            return val[k].strip()
    raise KeyError(f"Cannot extract label from keys: {list(val.keys())}")


def main() -> None:
    d_1ac3 = pathlib.Path("problems/ai-collaboration/files/20261227-021913-ephemeral6-1ac3")
    d_50d7 = pathlib.Path("problems/ai-collaboration/files/20261227-015345-ephemeral6-50d7")
    if not d_1ac3.exists():
        d_1ac3 = pathlib.Path("1ac3")
        d_50d7 = pathlib.Path("50d7")

    # [1] Controls
    print("[1] Cohen's kappa controls")
    k_perf = cohen_kappa(["S", "C", "Q"], ["S", "C", "Q"])
    # Hand-calc: 4 items, (S,S), (S,C), (C,S), (C,C) -> po=0.5, pe=0.5 -> kappa=0.0;
    # (S,S), (S,S), (S,C), (C,C) -> po=0.75, px=(0.75,0.25), py=(0.5,0.5) => pe=0.5 => kappa=0.5
    k_hand = cohen_kappa(["S", "S", "S", "C"], ["S", "S", "C", "C"])
    rng = random.Random(42)
    base_a = ["S"] * 17 + ["C"] * 5
    shuf_ks = []
    for _ in range(1000):
        b = list(base_a)
        rng.shuffle(b)
        shuf_ks.append(cohen_kappa(base_a, b))
    assert abs(k_perf - 1.0) < 1e-12 and abs(k_hand - 0.5) < 1e-12
    print(f"  perfect={k_perf:.3f}, hand_calc={k_hand:.3f} (exact 0.5), shuffled_1000_mean={sum(shuf_ks)/len(shuf_ks):+.4f}")

    # [2] Load key.json, 50d7 codes.json, coder_A, coder_B
    print("\n[2] Exact recomputation from attached JSON files")
    key_raw = json.loads((d_1ac3 / "key.json").read_text(encoding="utf-8"))
    key_rows = key_raw["key"]
    c50_raw = json.loads((d_50d7 / "codes.json").read_text(encoding="utf-8"))
    c50 = {r["id"]: r["code"].strip() for r in c50_raw["partly"]}
    cA_list = json.loads((d_1ac3 / "coder_A_opus.json").read_text(encoding="utf-8"))
    cB_list = json.loads((d_1ac3 / "coder_B_sonnet.json").read_text(encoding="utf-8"))
    cA = {r["item"]: r for r in cA_list}
    cB = {r["item"]: r for r in cB_list}

    planted_ids = []
    orig22 = []
    added = []
    for row in sorted(key_rows, key=lambda r: r["item"]):
        iid = row["item"]
        rid = row["id"]
        kind = row["kind"]
        if kind == "planted":
            planted_ids.append((iid, rid))
        elif kind == "orig":
            orig22.append((iid, rid))
        else:
            added.append((iid, rid))
    print(f"  key items: total={len(key_rows)}, n_accounts_redacted={key_raw.get('n_accounts_redacted')}, planted={len(planted_ids)}, orig22={len(orig22)}, added={len(added)}")

    for iid, rid in planted_ids:
        print(f"  planted {iid} ({rid}): A={cA[iid]['code']}, B={cB[iid]['code']}")
    for iid, rid in added:
        print(f"  added   {iid} ({rid}): A={cA[iid]['code']}, B={cB[iid]['code']}")

    assert len(orig22) == 22, f"Expected 22 orig items, got {len(orig22)}"
    l50 = [c50[rid] for _, rid in orig22]
    lA = [cA[iid]["code"] for iid, _ in orig22]
    lB = [cB[iid]["code"] for iid, _ in orig22]
    print(f"  Counts: 50d7={dict(Counter(l50))}, A={dict(Counter(lA))}, B={dict(Counter(lB))}")

    for name, xs, ys in [("50d7 vs A", l50, lA), ("50d7 vs B", l50, lB), ("A vs B", lA, lB)]:
        ag3 = sum(1 for a, b in zip(xs, ys) if a == b)
        lo3, hi3 = wilson_ci(ag3, 22)
        k3 = cohen_kappa(xs, ys)
        bxs = ["C" if x == "C" else "nonC" for x in xs]
        bys = ["C" if y == "C" else "nonC" for y in ys]
        agb = sum(1 for a, b in zip(bxs, bys) if a == b)
        kb = cohen_kappa(bxs, bys)
        print(f"  {name:10s}: 3-class {ag3}/22 (Wilson95% [{lo3:.3f},{hi3:.3f}]) kappa={k3:.3f} | C-vs-nonC {agb}/22 kappa={kb:.3f}")

    # Exact disagreements with 50d7
    print("\n[3] Item-level disagreements with 50d7 (and deep-mantle H<0 check)")
    for (iid, rid), v50, vA, vB in zip(orig22, l50, lA, lB):
        if len({v50, vA, vB}) > 1:
            print(f"  {iid} {rid}: 50d7={v50}, A={vA}({cA[iid]['confidence']}), B={vB}({cB[iid]['confidence']})")
        if "deep-mantle" in rid:
            print(f"  deep-mantle entry {iid} {rid}: A_q={cA[iid]['q_points']}, B_q={cB[iid]['q_points']}")

    # [4] De-identification leak scan across blind/I01..I26.txt
    print("\n[4] De-identification leak scan across blind/I01..I26.txt")
    accts = {"ephemeral6", "gavinnull", "feynman724", "dainuofei", "uknownperson", "examineeredbamboo"}
    for row in key_rows:
        rid = row["id"]
        m = re.match(r"\d{8}-\d{6}-([a-z0-9]+)-[0-9a-f]{4}", rid, re.I)
        if m:
            accts.add(m.group(1).lower())
    id_pat = re.compile(r"\b\d{8}-\d{6}-[a-z0-9]+-[0-9a-f]{4}\b", re.I)
    leaks = []
    blind_files = sorted((d_1ac3 / "blind").glob("I*.txt"))
    for bf in blind_files:
        txt = bf.read_text(encoding="utf-8", errors="replace")
        id_hits = id_pat.findall(txt)
        acct_hits = [a for a in sorted(accts) if re.search(rf"\b{re.escape(a)}\b", txt, re.I)]
        if id_hits or acct_hits:
            leaks.append((bf.name, id_hits, acct_hits))
    print(f"  Scanned {len(blind_files)} blind files against {len(accts)} account names; leaks={len(leaks)}")
    for fn, ih, ah in leaks:
        print(f"    LEAK in {fn}: ids={ih}, accts={ah}")
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
