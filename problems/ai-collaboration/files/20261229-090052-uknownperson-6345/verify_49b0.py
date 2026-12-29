"""Independent git-object verification of ai-collaboration/20261226-150928-ephemeral6-49b0.

Reads commit 883b5ec1 strictly via git objects (never executes author stats.py).
Writes UTF-8 report directly to the specified output file.
"""
from collections import Counter, defaultdict
import json
import math
import re
import statistics
import subprocess
import sys

COMMIT = "883b5ec1"
DOI_RE = re.compile(r"10\.\d{4,9}/[^\s\"'<>\]\)）,，;；]+")


def git_ls_files(commit):
    proc = subprocess.run(
        ["git", "ls-tree", "-r", "--name-only", commit, "problems"],
        capture_output=True, text=True, encoding="utf-8", check=True,
    )
    return proc.stdout.splitlines()


def git_cat_batch(commit, paths):
    inp = "".join(f"{commit}:{p}\n" for p in paths).encode("utf-8")
    proc = subprocess.run(
        ["git", "cat-file", "--batch"],
        input=inp, capture_output=True, check=True,
    )
    raw = proc.stdout
    out = {}
    pos = 0
    for p in paths:
        nl = raw.index(b"\n", pos)
        size = int(raw[pos:nl].decode("utf-8").split()[2])
        body = raw[nl + 1: nl + 1 + size].decode("utf-8", errors="replace")
        out[p] = body
        pos = nl + 1 + size + 1
    return out


def parse_entry(path, text):
    parts = path.split("/")
    topic = parts[1]
    rid = parts[3][:-3]
    meta = {}
    body = text
    title = ""
    if text.startswith("---"):
        m = re.match(r"^---\r?\n(.*?)\r?\n---\r?\n(.*)$", text, re.S)
        if m:
            fm, body = m.group(1), m.group(2)
            for line in fm.splitlines():
                if ":" in line:
                    k, v = line.split(":", 1)
                    meta[k.strip()] = v.strip().strip('"').strip("'")
    tm = re.search(r"^#\s+(.+)$", body, re.M)
    if tm:
        title = tm.group(1).strip()
    return {"id": rid, "topic": topic, "meta": meta, "title": title, "body": body}


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0)
    ph = k / n
    den = 1 + z * z / n
    ctr = (ph + z * z / (2 * n)) / den
    hw = z * math.sqrt((ph * (1 - ph) + z * z / (4 * n)) / n) / den
    return (max(0.0, ctr - hw), min(1.0, ctr + hw))


def model_family(ai_str):
    if not ai_str:
        return "未注明"
    if "原记录见附件" in ai_str or "整理" in ai_str or "未注明" in ai_str:
        return "未注明"
    s = ai_str.lower()
    has_c = "claude" in s
    has_g = ("gpt" in s) or ("codex" in s)
    has_d = "deepseek" in s
    if has_c and has_g:
        return "Claude+GPT"
    if has_c:
        return "Claude"
    if has_g:
        return "GPT"
    if has_d:
        return "DeepSeek"
    return "未注明"


def doc_type(rec):
    if rec["topic"] in ("pool", "paper-check", "oracle-bones", "engineering") or "paper" in rec["meta"]:
        return "文献"
    if "证明" in rec["title"] or "certificate" in rec["title"].lower() or rec["body"].count("证明") >= 3:
        return "证明"
    return "数值"


def clean_doi(s):
    return s.rstrip(".,;:)]}>\"'").lower()


def main():
    codes_path = sys.argv[1]
    out_path = sys.argv[2]
    all_files = git_ls_files(COMMIT)
    all_file_set = set(all_files)
    entry_paths = sorted(p for p in all_files if re.match(r"^problems/[^/]+/entries/[^/]+\.md$", p))
    contents = git_cat_batch(COMMIT, entry_paths)
    recs = {}
    for p, txt in contents.items():
        r = parse_entry(p, txt)
        recs[r["id"]] = r

    lines = []
    emit = lines.append

    emit(f"Total entry files at {COMMIT}: {len(recs)}")
    about_recs = [r for r in recs.values() if r["meta"].get("about")]
    by_res_all = Counter(r["meta"].get("result", "") for r in about_recs)
    emit(f"All records with `about`: {len(about_recs)}, by result: {dict(sorted(by_res_all.items()))}")

    same_acc = []
    cross = []
    for r in about_recs:
        res = r["meta"].get("result", "")
        if res not in ("holds", "partly", "fails"):
            continue
        tgt = recs.get(r["meta"]["about"])
        if not tgt:
            continue
        if r["meta"].get("by") == tgt["meta"].get("by"):
            same_acc.append((r, tgt))
        else:
            cross.append((r, tgt))

    emit(f"Same-account checks excluded: {len(same_acc)} ({[(r['id'], r['meta'].get('by'), r['meta'].get('result')) for r, _ in same_acc]})")
    res_cross = Counter(r["meta"].get("result", "") for r, _ in cross)
    emit(f"Cross-account checks: {len(cross)}, by result: {dict(sorted(res_cross.items()))}")
    assert len(cross) == 121
    assert res_cross["holds"] == 107 and res_cross["partly"] == 14 and res_cross["fails"] == 0

    def group_report(title, key_fn):
        g = defaultdict(lambda: [0, 0, 0])
        for r, tgt in cross:
            k = key_fn(r, tgt)
            g[k][0] += 1
            if r["meta"]["result"] == "holds":
                g[k][1] += 1
            else:
                g[k][2] += 1
        emit(f"\n-- {title} --")
        for k, (n, h, d) in sorted(g.items(), key=lambda kv: (-kv[1][0], str(kv[0]))):
            lo, hi = wilson(d, n)
            emit(f"  {k:22s}: {d:2d}/{n:3d} ({d/n:.3f})  Wilson95=[{lo:.3f}, {hi:.3f}]")

    group_report("Target model family", lambda r, t: model_family(t["meta"].get("ai", "")))
    group_report("Target topic", lambda r, t: t["topic"])
    group_report("Target doc type", lambda r, t: doc_type(t))
    group_report("Target author", lambda r, t: t["meta"].get("by", ""))
    group_report("Verifier / family", lambda r, t: f"{r['meta'].get('by','')}/{model_family(r['meta'].get('ai',''))}")
    group_report("Verifier decided", lambda r, t: r["meta"].get("decided", ""))
    group_report("Same vs cross family", lambda r, t: (
        "未注明" if model_family(t["meta"].get("ai", "")) == "未注明"
        else ("同系列" if model_family(r["meta"].get("ai", "")) == model_family(t["meta"].get("ai", "")) else "跨系列")
    ))

    # Inspect which targets have "整理" without "原记录见附件"
    odd_ai = [(t["id"], t["meta"].get("ai", "")) for _, t in cross if "整理" in t["meta"].get("ai", "") and "原记录见附件" not in t["meta"].get("ai", "")]
    emit(f"\nTargets with '整理' but not '原记录见附件' ({len(odd_ai)}): {odd_ai}")

    # Load original.json for migrated targets
    target_ids = sorted({t["id"] for _, t in cross})
    orig_exist = []
    for tid in target_ids:
        t = recs[tid]
        op = f"problems/{t['topic']}/files/{tid}/original.json"
        if op in all_file_set:
            orig_exist.append((tid, op))
    orig_data = git_cat_batch(COMMIT, [op for _, op in orig_exist])
    orig_map = {tid: json.loads(orig_data[op]) for tid, op in orig_exist}

    # Check migrated status by legacy- prefix vs original.json
    mig_prefix = [(r, t) for r, t in cross if t["id"].startswith("legacy-")]
    emit(f"\nMigrated targets (original.json): {sum(1 for r,t in cross if t['id'] in orig_map and r['meta']['result']!='holds')}/{sum(1 for _,t in cross if t['id'] in orig_map)}")
    emit(f"Migrated targets (legacy- prefix): {sum(1 for r,t in mig_prefix if r['meta']['result']!='holds')}/{len(mig_prefix)}")

    # Note: 4 migrated pool entries might not be named legacy-*; check any pool target without original.json
    pool_no_orig = sorted({t["id"] for _, t in cross if t["topic"] == "pool" and t["id"] not in orig_map})
    emit(f"Pool targets without original.json ({len(pool_no_orig)}): {pool_no_orig}")

    kind_g = defaultdict(lambda: [0, 0])
    for r, t in cross:
        k = orig_map[t["id"]].get("kind", "?") if t["id"] in orig_map else "(native)"
        kind_g[k][0] += 1
        if r["meta"]["result"] != "holds":
            kind_g[k][1] += 1
    emit(f"By migrated kind (from original.json): { {k: f'{v[1]}/{v[0]}' for k, v in sorted(kind_g.items())} }")

    # draft.artifact medians (TRUE median vs upper-middle xs[n//2])
    art_groups = defaultdict(list)
    for r, t in cross:
        if t["id"] not in orig_map:
            continue
        art = orig_map[t["id"]].get("draft", {}).get("artifact", "")
        grp = (r["meta"]["result"], "Feynman724" if t["meta"].get("by") == "Feynman724" else "其他账号")
        art_groups[grp].append(len(art))
    emit("\n-- draft.artifact character lengths (TRUE median vs upper-middle xs[n//2]) --")
    for grp in sorted(art_groups):
        xs = sorted(art_groups[grp])
        n = len(xs)
        med_true = statistics.median(xs)
        med_upper = xs[n // 2]
        emit(f"  {grp[0]:6s} / {grp[1]:10s}: n={n:2d}, true_median={med_true}, upper_xs[n//2]={med_upper}, range={xs[0]}..{xs[-1]}")
        if med_true != med_upper:
            emit(f"    [DISCREPANCY] even n={n}: reported upper-middle {med_upper} vs true median {med_true}")

    # Multiple checks on same record
    by_tgt = defaultdict(list)
    for r, t in cross:
        by_tgt[t["id"]].append((r["id"], r["meta"].get("by"), r["meta"]["result"]))
    multi = {tid: vs for tid, vs in by_tgt.items() if len(vs) >= 2}
    emit(f"\nUnique checked targets: {len(by_tgt)}, with >=2 cross-account checks: {len(multi)}")
    for tid, vs in sorted(multi.items()):
        emit(f"  {tid}: {vs}")

    # DOI grouping across non-verification entries
    doi_groups = defaultdict(list)
    non_ver_with_doi = 0
    checked_set = set(by_tgt.keys())
    for r in recs.values():
        if r["meta"].get("about"):
            continue
        doi = r["meta"].get("paper", "")
        if doi:
            m = DOI_RE.search(doi)
            doi = clean_doi(m.group(0)) if m else ""
        if not doi:
            m = DOI_RE.search(r["body"])
            doi = clean_doi(m.group(0)) if m else ""
        if doi:
            non_ver_with_doi += 1
            doi_groups[doi].append(r["id"])
    multi_doi = {d: ids for d, ids in doi_groups.items() if len(ids) >= 2}
    multi_doi_checked = {d: ids for d, ids in multi_doi.items() if any(i in checked_set for i in ids)}
    emit(f"\nDOI grouping (non-verification entries): {non_ver_with_doi} records, {len(doi_groups)} DOIs, {len(multi_doi)} DOIs with >=2 records, {len(multi_doi_checked)} with >=1 checked")
    for d, ids in sorted(multi_doi_checked.items()):
        emit(f"  {d}: {[(i, i in checked_set) for i in sorted(ids)]}")

    # codes.json audit
    with open(codes_path, "r", encoding="utf-8") as f:
        codes_obj = json.load(f)
    codes_list = codes_obj["codes"]
    partly_ids = {r["id"] for r, _ in cross if r["meta"]["result"] == "partly"}
    coded_ids = {e["verification"] for e in codes_list}
    emit(f"\n-- codes.json audit --")
    emit(f"  Covers exact 14 partly IDs: {coded_ids == partly_ids} (len={len(codes_list)})")
    cat_total = Counter()
    cat_sure = Counter()
    cat_records = defaultdict(set)
    unsure_items = []
    for e in codes_list:
        cid = e["verification"]
        for it in e["items"]:
            c = it["cat"]
            cat_total[c] += 1
            if it.get("sure", True):
                cat_sure[c] += 1
            else:
                unsure_items.append((cid, c, it.get("what", "")))
            cat_records[c].add(cid)
    emit(f"  Total sub-claims: {sum(cat_total.values())}, sure: {sum(cat_sure.values())}, unsure: {len(unsure_items)}")
    for c in sorted(cat_total):
        emit(f"    {c}: total={cat_total[c]}, sure={cat_sure[c]}, records={len(cat_records[c])}/14")
    emit(f"  Items marked sure=false ({len(unsure_items)}):")
    for cid, c, what in unsure_items:
        emit(f"    {cid} [{c}]: {what}")

    # Check the 4 records with unsure items + `0d06`/`538d`/`f04d`/`43d4`/`kmec-bottom-balance` text cues
    emit("\n-- Text check on `sure` flags (looking for hedging in disagreement field) --")
    for e in codes_list:
        cid = e["verification"]
        r = recs[cid]
        dis = r["meta"].get("disagreement", "")
        hedge = any(w in dis for w in ("可能", "也许", "未必", "无法确定", "需另", "属措辞"))
        n_unsure = sum(1 for it in e["items"] if not it.get("sure", True))
        emit(f"  {cid}: items={len(e['items'])}, unsure={n_unsure}, hedge_in_disagreement={hedge} | dis={dis[:140]}")

    # Check exact negative control: 0 fails
    assert all(r["meta"]["result"] != "fails" for r in about_recs)
    emit("\n[NEG] Confirmed 0 `fails` records across all 864 entries at 883b5ec1: PASS")

    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Wrote {len(lines)} lines to {out_path}")


if __name__ == "__main__":
    main()
