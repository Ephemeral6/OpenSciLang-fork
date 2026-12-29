"""Independent verification of OpenSciLang record 20261227-015345-ephemeral6-50d7.

Reads repository snapshots at commits 5e802b36f and 883b5ec1 directly from git
without modifying any repository files or executing author code.
Recomputes cross-account verification counts, Wilson 95% intervals, keyword
rule hits on holds/partly, counterfactual World status changes (via tools/lib.py
read-only in memory), multi-account target records, and inter-coder agreement
against the original codes.json.
"""

import json
import math
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

COMMIT_CUR = "5e802b36f"
COMMIT_OLD = "883b5ec1"
C_CLASS = {
    "20261226-151758-ephemeral6-767b",
    "20261226-151900-ephemeral6-cb6f",
    "20261226-152216-ephemeral6-0125",
    "20261226-152217-ephemeral6-bff3",
    "20261226-152218-ephemeral6-abff",
}

# Independent coding completed after reading each of the 22 partly entries at 5e802b36f
# before inspecting the original codes.json.
INDEPENDENT_CODES = {
    "20261226-060834-gavinnull-0d06": "S",
    "20261226-061210-gavinnull-8b6e": "S",
    "20261226-061604-gavinnull-06b6": "S",
    "20261226-063733-gavinnull-7084": "Q",
    "20261226-072813-gavinnull-9f3b": "S",
    "20261226-072815-gavinnull-43d4": "S",
    "20261226-091848-gavinnull-18ab": "S",
    "20261226-092155-gavinnull-f04d": "S",
    "20261226-092426-gavinnull-538d": "S",
    "20261226-092808-gavinnull-67d5": "S",
    "20261226-093644-gavinnull-fc72": "S",
    "20261226-151758-ephemeral6-767b": "C",
    "20261226-151900-ephemeral6-cb6f": "C",
    "20261226-152216-ephemeral6-0125": "C",
    "20261226-152217-ephemeral6-bff3": "C",
    "20261226-152218-ephemeral6-abff": "C",
    "20261226-173413-ephemeral6-83f5": "S",
    "20261226-181357-ephemeral6-48cb": "S",
    "deep-mantle-table-audit": "S",
    "kmec-bottom-balance": "S",
    "pig-pressure-power": "S",
    "verify-7-pv-yield": "S",
}

KW_PATTERN = re.compile(
    r"(?:未|没有|没)[^。；;\n]{0,12}?(?:核|复核|复算|重跑|重做|运行|检查|验证|核实|重新)"
)
KW_PATTERN_LOOSE = re.compile(
    r"(?:未|没有|没).{0,12}?(?:核|复核|复算|重跑|重做|运行|检查|验证|核实|重新)"
)


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return p, max(0.0, center - half), min(1.0, center + half)


def cohen_kappa(labels_a, labels_b):
    assert len(labels_a) == len(labels_b) and labels_a
    n = len(labels_a)
    po = sum(a == b for a, b in zip(labels_a, labels_b)) / n
    cats = sorted(set(labels_a) | set(labels_b))
    pe = sum(
        (labels_a.count(c) / n) * (labels_b.count(c) / n) for c in cats
    )
    if abs(1.0 - pe) < 1e-12:
        return 1.0 if po == 1.0 else 0.0
    return (po - pe) / (1.0 - pe)


def git_entries(commit):
    out = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", commit, "problems"]
    ).decode("utf-8")
    paths = sorted(
        p
        for p in out.splitlines()
        if re.match(r"^problems/[^/]+/entries/[^/]+\.md$", p)
    )
    inp = "".join(f"{commit}:{p}\n" for p in paths).encode("utf-8")
    raw = subprocess.check_output(["git", "cat-file", "--batch"], input=inp)
    pos = 0
    files = {}
    for p in paths:
        nl = raw.index(b"\n", pos)
        size = int(raw[pos:nl].decode("utf-8").split()[2])
        pos = nl + 1
        files[p] = raw[pos : pos + size].decode("utf-8", errors="replace")
        pos += size + 1
    return files


def parse_entry(path, text):
    lines = text.replace("\r\n", "\n").split("\n")
    meta = {}
    i = 0
    if lines and lines[0].strip() == "---":
        i = 1
        while i < len(lines) and lines[i].strip() != "---":
            m = re.match(r"^([a-zA-Z_]+):\s*(.*)$", lines[i])
            if m:
                meta[m.group(1)] = m.group(2).strip()
            i += 1
        i += 1
    body = "\n".join(lines[i:])
    sec = {}
    cur, buf = None, []
    for ln in body.split("\n"):
        if ln.startswith("## "):
            if cur is not None:
                sec[cur] = "\n".join(buf).strip()
            cur, buf = ln[3:].strip(), []
        else:
            buf.append(ln)
    if cur is not None:
        sec[cur] = "\n".join(buf).strip()
    topic = path.split("/")[1]
    rid = path.split("/")[-1][:-3]
    return {"id": rid, "topic": topic, "path": path, "meta": meta, "sec": sec}


def has_evidence(entry):
    return any(entry["sec"].get(k, "").strip() for k in ("依据", "Evidence"))


def cross_verifications(parsed):
    cross = {}
    excluded = []
    for rid, e in parsed.items():
        res = e["meta"].get("result", "")
        about = e["meta"].get("about", "")
        if res in ("holds", "partly", "fails") and about in parsed:
            tgt = parsed[about]
            if e["meta"].get("by", "").lower() != tgt["meta"].get("by", "").lower():
                if has_evidence(tgt):
                    cross[rid] = e
                else:
                    excluded.append((rid, about, tgt["topic"]))
    return cross, excluded


def main():
    import types

    repo_root = subprocess.check_output(
        ["git", "rev-parse", "--show-toplevel"]
    ).decode("utf-8").strip()
    os.chdir(repo_root)
    # Load tools/lib.py from snapshot COMMIT_CUR (read-only in memory)
    lib_src = subprocess.check_output(
        ["git", "show", f"{COMMIT_CUR}:tools/lib.py"]
    ).decode("utf-8")
    lib = types.ModuleType("lib_5e802b36f")
    lib.__dict__["__file__"] = os.path.join(repo_root, "tools", "lib.py")
    exec(lib_src, lib.__dict__)

    files_old = git_entries(COMMIT_OLD)
    files_cur = git_entries(COMMIT_CUR)
    parsed_old = {
        parse_entry(p, t)["id"]: parse_entry(p, t) for p, t in files_old.items()
    }
    parsed_cur = {
        parse_entry(p, t)["id"]: parse_entry(p, t) for p, t in files_cur.items()
    }
    cross_old, excl_old = cross_verifications(parsed_old)
    cross_cur, excl_cur = cross_verifications(parsed_cur)

    print(f"Snapshot {COMMIT_OLD}: entries={len(parsed_old)}, cross={len(cross_old)}, excluded_no_ev={len(excl_old)}, results={dict(Counter(e['meta']['result'] for e in cross_old.values()))}")
    print(f"Snapshot {COMMIT_CUR}: entries={len(parsed_cur)}, cross={len(cross_cur)}, excluded_no_ev={len(excl_cur)}, results={dict(Counter(e['meta']['result'] for e in cross_cur.values()))}")
    added = set(cross_cur) - set(cross_old)
    removed = set(cross_old) - set(cross_cur)
    print(f"Delta {COMMIT_OLD}->{COMMIT_CUR}: added={len(added)} {dict(Counter(cross_cur[k]['meta']['result'] for k in added))}, removed={len(removed)}")

    # Compare against attached study.json IDs (read-only data comparison)
    study_path = os.path.join(
        repo_root,
        "problems/ai-collaboration/files/20261227-015345-ephemeral6-50d7/study.json",
    )
    with open(study_path, encoding="utf-8") as f:
        study = json.load(f)
    study_verify_ids = set(study["metrics"]["verify"]["ids"])
    study_disagree_ids = set(study["metrics"]["disagree"]["ids"])
    our_verify_ids = set(cross_cur)
    our_partly_ids = {
        k for k, v in cross_cur.items() if v["meta"]["result"] == "partly"
    }
    print(
        f"Compare vs study.json: verify={len(study_verify_ids)} diff_ours={sorted(our_verify_ids - study_verify_ids)} diff_study={sorted(study_verify_ids - our_verify_ids)}"
    )
    print(
        f"Compare vs study.json: disagree={len(study_disagree_ids)} exact_match_partly={our_partly_ids == study_disagree_ids}"
    )

    # Compare independent coding vs original codes.json
    orig_codes_path = os.path.join(
        repo_root,
        "problems/ai-collaboration/files/20261227-015345-ephemeral6-50d7/codes.json",
    )
    with open(orig_codes_path, encoding="utf-8") as f:
        orig_codes_data = json.load(f)
    orig_codes = {x["id"]: x["code"] for x in orig_codes_data["partly"]}
    ids_sorted = sorted(our_partly_ids)
    assert set(ids_sorted) == set(INDEPENDENT_CODES) == set(orig_codes)
    print("\n== Coding comparison (22 partly records) ==")
    print("Original counts:", dict(Counter(orig_codes.values())))
    print("Independent counts:", dict(Counter(INDEPENDENT_CODES.values())))
    old_partly = [k for k in ids_sorted if k in cross_old]
    new_partly = [k for k in ids_sorted if k in added]
    print("Old 14 independent:", dict(Counter(INDEPENDENT_CODES[k] for k in old_partly)))
    print("New 8 independent:", dict(Counter(INDEPENDENT_CODES[k] for k in new_partly)))
    la = [INDEPENDENT_CODES[k] for k in ids_sorted]
    lb = [orig_codes[k] for k in ids_sorted]
    ba = ["C" if c == "C" else "SQ" for c in la]
    bb = ["C" if c == "C" else "SQ" for c in lb]
    print(
        f"3-way (S/Q/C) exact match: {sum(a == b for a, b in zip(la, lb))}/22, kappa={cohen_kappa(la, lb):.4f}"
    )
    print(
        f"Binary (C vs S/Q) exact match: {sum(a == b for a, b in zip(ba, bb))}/22, kappa={cohen_kappa(ba, bb):.4f}"
    )
    for k in ids_sorted:
        if INDEPENDENT_CODES[k] != orig_codes[k]:
            print(f"  Diff: {k} indep={INDEPENDENT_CODES[k]} orig={orig_codes[k]}")

    # Proportions & Wilson 95% CIs
    print("\n== Proportions (Wilson 95% CI) ==")
    for label, k, n in [
        ("partly / all", 22, 178),
        ("S+Q / all", 17, 178),
        ("C / partly", 5, 22),
        ("C / new partly", 5, 8),
    ]:
        p, lo, hi = wilson_ci(k, n)
        print(f"  {label}: {k}/{n} = {p:.4f} ({lo:.3f}-{hi:.3f})")

    # Breakdown by account & topic
    print("\n== By reviewer account ==")
    by_acc = defaultdict(Counter)
    by_acc_tot = Counter()
    for k, e in cross_cur.items():
        acc = e["meta"].get("by", "")
        by_acc_tot[acc] += 1
        if e["meta"]["result"] == "partly":
            by_acc[acc][INDEPENDENT_CODES[k]] += 1
    for acc in sorted(by_acc_tot):
        print(f"  {acc}: {dict(by_acc[acc])} / {by_acc_tot[acc]}")

    print("\n== By target topic ==")
    by_top = defaultdict(Counter)
    by_top_tot = Counter()
    for k, e in cross_cur.items():
        tgt_top = parsed_cur[e["meta"]["about"]]["topic"]
        by_top_tot[tgt_top] += 1
        if e["meta"]["result"] == "partly":
            by_top[tgt_top][INDEPENDENT_CODES[k]] += 1
    for top in sorted(by_top_tot):
        print(f"  {top}: {dict(by_top[top])} / {by_top_tot[top]}")

    # Counterfactual World status using tools/lib.py (read-only in memory)
    print("\n== Counterfactual World status (C -> holds) ==")
    w0 = lib.World(files_cur)
    files_cf = dict(files_cur)
    changed_files = 0
    for path, text in files_cur.items():
        rid = path.split("/")[-1][:-3]
        if rid in C_CLASS:
            new_text, nsub = re.subn(
                r"^result:\s*partly\s*$", "result: holds", text, count=1, flags=re.M
            )
            assert nsub == 1, f"Failed to rewrite {rid}"
            files_cf[path] = new_text
            changed_files += 1
    assert changed_files == 5
    w1 = lib.World(files_cf)
    claim_ids = sorted(xid for xid in w0.entries if w0.entries[xid].claim)
    dis_0 = [xid for xid in claim_ids if w0.mark(xid) == "已验证，结论有分歧"]
    dis_1 = [xid for xid in claim_ids if w1.mark(xid) == "已验证，结论有分歧"]
    shk_0 = [xid for xid in claim_ids if w0.shaken_at(xid)]
    shk_1 = [xid for xid in claim_ids if w1.shaken_at(xid)]
    print(f"Claims at {COMMIT_CUR}: {len(claim_ids)}")
    print(f"Before: disagree={len(dis_0)}, shaken={len(shk_0)}")
    print(f"After : disagree={len(dis_1)}, shaken={len(shk_1)}")
    status_changes = [
        (xid, w0.mark(xid), w1.mark(xid))
        for xid in claim_ids
        if w0.mark(xid) != w1.mark(xid)
    ]
    print(f"Status changes: {len(status_changes)}")
    for xid, m0, m1 in status_changes:
        print(f"  {xid}: {m0} -> {m1}")
    shaken_removed = [xid for xid in shk_0 if xid not in shk_1]
    print(f"Shaken removed: {len(shaken_removed)} -> {shaken_removed}")
    for xid in shk_0:
        print(f"  shaken {xid}: causes={tuple(sorted(w0.why_shaken(xid)))}")

    # Keyword rule on holds & partly + inspect original 20-entry holds_sample
    print("\n== Keyword rule (holds and partly) ==")
    holds_ids = sorted(k for k, v in cross_cur.items() if v["meta"]["result"] == "holds")
    def kw_hit(entry, pat=KW_PATTERN):
        txt = (
            entry["meta"].get("redid", "")
            + "\n"
            + entry["sec"].get("不确定之处", "")
            + "\n"
            + entry["sec"].get("Uncertainties", "")
        )
        return bool(pat.search(txt))

    h_hits = sum(kw_hit(cross_cur[k]) for k in holds_ids)
    h_hits_loose = sum(kw_hit(cross_cur[k], KW_PATTERN_LOOSE) for k in holds_ids)
    loose_only = [
        (k, KW_PATTERN_LOOSE.search(
            cross_cur[k]["meta"].get("redid", "") + "\n" + cross_cur[k]["sec"].get("不确定之处", "")
        ).group(0))
        for k in holds_ids
        if kw_hit(cross_cur[k], KW_PATTERN_LOOSE) and not kw_hit(cross_cur[k])
    ]
    p_hits = sum(kw_hit(cross_cur[k]) for k in ids_sorted)
    c_hits = sum(kw_hit(cross_cur[k]) for k in sorted(C_CLASS))
    hp, hlo, hhi = wilson_ci(h_hits, len(holds_ids))
    print(f"holds hit (no-punct): {h_hits}/{len(holds_ids)} = {hp:.4f} ({hlo:.3f}-{hhi:.3f})")
    print(f"holds hit (loose .{{0,12}}?): {h_hits_loose}/{len(holds_ids)}; diff={loose_only}")
    print(f"partly hit: {p_hits}/{len(ids_sorted)}, C-class hit: {c_hits}/5")

    sample_map = orig_codes_data["holds_sample"]
    agree = 0
    print(f"\n== Checking original 20-entry holds_sample ==")
    for sid, human in sample_map.items():
        r = kw_hit(cross_cur[sid])
        if r == human:
            agree += 1
        else:
            e = cross_cur[sid]
            print(f"  FN/FP {sid}: orig_human={human} rule={r}")
            print(f"    redid: {e['meta'].get('redid','')[:160]}")
            print(f"    uncert: {e['sec'].get('不确定之处','')[:160].replace(chr(10),' ')}")
    print(f"Rule vs original holds_sample agreement: {agree}/20")

    # Multi-account targets
    print("\n== Targets with >=2 distinct reviewer accounts ==")
    by_tgt = defaultdict(list)
    for k, e in cross_cur.items():
        by_tgt[e["meta"]["about"]].append(
            (k, e["meta"]["by"], e["meta"]["result"])
        )
    multi = sorted(
        (t, sorted(vs))
        for t, vs in by_tgt.items()
        if len({v[1].lower() for v in vs}) >= 2
    )
    print(f"Count: {len(multi)}")
    for t, vs in multi:
        fmt = "; ".join(f"{k}({by},{res})" for k, by, res in vs)
        print(f"  {t}: {fmt}")

    # Synthetic negative/positive controls for keyword rule & coding perturbation
    print("\n== Synthetic controls ==")
    assert not KW_PATTERN.search("全部结果已独立复算并完全一致。")
    assert KW_PATTERN.search("未重跑完整二维模拟")
    assert KW_PATTERN.search("没有复核表 2")
    c_mod = dict(INDEPENDENT_CODES)
    c_mod["20261226-151758-ephemeral6-767b"] = "S"
    assert Counter(c_mod.values())["C"] == 4
    print("Controls passed: kw_neg=False, kw_pos1=True, kw_pos2=True, perturb_C_to_S: C=5->4")


if __name__ == "__main__":
    import io
    buf = io.StringIO()
    old_stdout = sys.stdout
    try:
        sys.stdout = buf
        main()
    finally:
        sys.stdout = old_stdout
    text = buf.getvalue()
    out_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output.txt")
    with open(out_file, "w", encoding="utf-8", newline="\n") as fout:
        fout.write(text)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    print(text, end="")
