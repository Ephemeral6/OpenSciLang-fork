#!/usr/bin/env python3
"""Independently verify WALS CLDF v2020.6 derived word-order features (95A, 96A, 97A)
against component features (83A with 85A, 90A, 87A), run the 81A vs 83A control,
and inspect cldf-datasets/wals GitHub issues #20, #34, and #39.

Uses only public GitHub URLs and Python standard library.
No personal information or local paths are included.
"""

from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import io
import json
import urllib.error
import urllib.request

WALS_TAG = "v2020.6"
RAW_BASE = f"https://raw.githubusercontent.com/cldf-datasets/wals/{WALS_TAG}/cldf"
API_BASE = "https://api.github.com/repos/cldf-datasets/wals"
TIMEOUT = 25
UA = "OpenSciLang-audit/1.0"

# Derived feature -> (component1, component2)
DERIVED = {
    "95A": ("83A", "85A"),  # OV/VO + Post/Prep
    "96A": ("83A", "90A"),  # OV/VO + RelN/NRel
    "97A": ("83A", "87A"),  # OV/VO + AdjN/NAdj
}


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        return resp.read().decode("utf-8")


def parse_csv(text: str) -> list[dict]:
    return list(csv.DictReader(io.StringIO(text)))


def derive_value(df: str, c1: str, c2: str) -> str:
    """WALS 95A/96A/97A combination rule verified directly against codes.csv.
    Note: 90A flips 1/2 relative to 85A/87A (90A: 1=NRel, 2=RelN; 96A: 1=OV+RelN, 2=OV+NRel, 3=VO+RelN, 4=VO+NRel)."""
    if c1 not in ("1", "2") or c2 not in ("1", "2"):
        return "5"
    if df == "96A":
        return {("1", "2"): "1", ("1", "1"): "2", ("2", "2"): "3", ("2", "1"): "4"}[(c1, c2)]
    return {("1", "1"): "1", ("1", "2"): "2", ("2", "1"): "3", ("2", "2"): "4"}[(c1, c2)]


def main() -> int:
    run_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"run_utc={run_utc}")
    print(f"wals_tag={WALS_TAG}")
    print(f"source_base={RAW_BASE}")

    codes = parse_csv(fetch_text(f"{RAW_BASE}/codes.csv"))
    languages = {row["ID"]: row for row in parse_csv(fetch_text(f"{RAW_BASE}/languages.csv"))}
    values_rows = parse_csv(fetch_text(f"{RAW_BASE}/values.csv"))
    print(f"loaded languages={len(languages)} values={len(values_rows)} codes={len(codes)}")

    # Print code labels for target features to confirm encoding
    print("\n--- Code definitions (from codes.csv) ---")
    for feat in ("83A", "85A", "87A", "90A", "95A", "96A", "97A", "81A"):
        fc = [(r["Number"], r["Name"]) for r in codes if r["Parameter_ID"] == feat]
        fc.sort(key=lambda x: int(x[0]))
        print(f"  {feat}: " + "; ".join(f"{n}={name}" for n, name in fc))

    # Build lookup: lang_id -> feat -> (value_number, source)
    data = defaultdict(dict)
    for row in values_rows:
        pid = row["Parameter_ID"]
        if pid in ("81A", "83A", "85A", "87A", "90A", "95A", "96A", "97A"):
            # Code_ID looks like '95A-4' -> extract numeric code
            val = row["Value"]
            cid = row["Code_ID"].split("-")[-1] if row.get("Code_ID") else val
            data[row["Language_ID"]][pid] = (cid, row.get("Source", "").strip())

    print("\n--- Derived feature consistency checks ---")
    orphan_records = []
    langs_with_comp_no_derived = defaultdict(set)

    for df, (p1, p2) in DERIVED.items():
        stats = Counter()
        for lid, feats in data.items():
            has_d = df in feats
            has_1 = p1 in feats
            has_2 = p2 in feats
            if has_1 and has_2 and not has_d:
                stats["comp_present_derived_missing"] += 1
                langs_with_comp_no_derived[lid].add(df)
            if not has_d:
                continue
            dv, dsrc = feats[df]
            if not has_1 or not has_2:
                if dv in ("1", "2", "3", "4"):
                    stats["orphan_definite_1_to_4"] += 1
                    orphan_records.append((lid, df, dv, dsrc, feats.get(p1), feats.get(p2)))
                else:
                    stats["orphan_other_5"] += 1
                continue
            c1, _ = feats[p1]
            c2, _ = feats[p2]
            exp = derive_value(df, c1, c2)
            if dv == exp:
                stats["exact_match"] += 1
            elif dv in ("1", "2", "3", "4") and exp in ("1", "2", "3", "4"):
                stats["hard_contradiction"] += 1
            else:
                stats["soft_mismatch"] += 1
        print(f"  {df} ({p1}+{p2}): {dict(sorted(stats.items()))}")

    print(f"\ncomponent_present_derived_missing_pairs={sum(len(v) for v in langs_with_comp_no_derived.values())}, distinct_langs={len(langs_with_comp_no_derived)}")

    # Organize languages by genus
    by_genus = defaultdict(list)
    for lid, meta in languages.items():
        by_genus[meta.get("Genus", "")].append(lid)

    print("\n--- Orphan definite (1-4) derived values & same-genus candidates ---")
    print(f"total_orphan_records={len(orphan_records)}, distinct_languages={len({x[0] for x in orphan_records})}")
    for lid, df, dv, dsrc, f1, f2 in sorted(orphan_records):
        p1, p2 = DERIVED[df]
        meta = languages[lid]
        genus = meta.get("Genus", "")
        cands_no_d = []
        cands_all = []
        for other in by_genus[genus]:
            if other == lid:
                continue
            of = data.get(other, {})
            if p1 in of and p2 in of:
                if derive_value(df, of[p1][0], of[p2][0]) == dv:
                    name_o = languages[other]["Name"]
                    cands_all.append(f"{other}({name_o})")
                    if df not in of:
                        cands_no_d.append(f"{other}({name_o})")
        print(
            f"  {lid} ({meta['Name']}, genus={genus}): {df}={dv}, source='{dsrc}', "
            f"{p1}={f1[0] if f1 else None}, {p2}={f2[0] if f2 else None}"
        )
        print(f"    same-genus matching & missing {df}: {cands_no_d}")
        print(f"    same-genus matching (all): {cands_all}")

    # Control: 81A (SOV/SVO/VSO/VOS/OVS/OSV/no dom) vs 83A (OV=1, VO=2, no dom=3)
    # 81A: 1=SOV(OV), 2=SVO(VO), 3=VSO(VO), 4=VOS(VO), 5=OVS(OV), 6=OSV(OV), 7=No dominant
    map_81_to_83 = {"1": "1", "2": "2", "3": "2", "4": "2", "5": "1", "6": "1"}
    ctrl_contra = []
    ctrl_match = 0
    for lid, feats in data.items():
        if "81A" in feats and "83A" in feats:
            v81 = feats["81A"][0]
            v83 = feats["83A"][0]
            if v81 in map_81_to_83 and v83 in ("1", "2"):
                if map_81_to_83[v81] == v83:
                    ctrl_match += 1
                else:
                    ctrl_contra.append((lid, languages[lid]["Name"], v81, v83))
    print(f"\n--- Control: 81A vs 83A ---")
    print(f"  matches={ctrl_match}, hard_contradictions={len(ctrl_contra)}: {ctrl_contra}")

    # Check maintainer GitHub issues #20, #34, #39 and latest release
    print("\n--- GitHub issues (cldf-datasets/wals) ---")
    for num in (20, 34, 39):
        try:
            iss = json.loads(fetch_text(f"{API_BASE}/issues/{num}"))
            print(f"  #{num} [{iss['state']}] title={iss['title']!r} comments={iss['comments']} updated={iss['updated_at']}")
        except urllib.error.URLError as exc:
            print(f"  #{num} ERROR: {exc}")

    try:
        tags = json.loads(fetch_text(f"{API_BASE}/tags?per_page=5"))
        print("  latest_tags=" + str([t["name"] for t in tags]))
    except urllib.error.URLError as exc:
        print(f"  tags ERROR: {exc}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
