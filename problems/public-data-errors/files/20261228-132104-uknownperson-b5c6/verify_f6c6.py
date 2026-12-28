"""Independent verification script for OpenSciLang record 20261227-111801-gavinnull-f6c6.

Usage:
    python verify_f6c6.py <wals-root-dir>

Expects <wals-root-dir>/{v2014,v2020,v2020.6}/{values.csv,languages.csv,codes.csv}
downloaded from https://raw.githubusercontent.com/cldf-datasets/wals/<tag>/cldf/ (CC BY 4.0).
Uses Python standard library only.
"""
import csv
import hashlib
import sys
from collections import Counter, defaultdict
from pathlib import Path

# Mapping: combined feature -> (base feature 83A, paired feature, derive_fn)
# Derived codes verified against codes.csv in run().
PAIRS = [
    ("95A", "83A", "85A"),  # Object-Verb & Adposition-Noun
    ("96A", "83A", "90A"),  # Object-Verb & Relative Clause-Noun
    ("97A", "83A", "87A"),  # Object-Verb & Adjective-Noun
]


def derive_value(comb: str, v83: int, v2: int) -> int:
    """Return 1..4 if both components in {1, 2}, else 5."""
    if v83 not in (1, 2) or v2 not in (1, 2):
        return 5
    # Verify mapping matches WALS definitions:
    # 95A: 1=OV&Postp, 2=OV&Prep, 3=VO&Postp, 4=VO&Prep
    # 96A: 1=OV&RelN, 2=OV&NRel, 3=VO&RelN, 4=VO&NRel  (90A: 1=NRel, 2=RelN)
    # 97A: 1=OV&AdjN, 2=OV&NAdj, 3=VO&AdjN, 4=VO&NAdj  (87A: 1=AdjN, 2=NAdj)
    if comb == "96A":
        second = 1 if v2 == 2 else 2  # 90A=2 (RelN) -> 1, 90A=1 (NRel) -> 2
    else:
        second = v2
    return (v83 - 1) * 2 + second


def load_csv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def check_version(root: Path, tag: str):
    d = root / tag
    print(f"\n==================== {tag} ====================")
    for fn in ("values.csv", "languages.csv", "codes.csv"):
        p = d / fn
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        print(f"  {fn}: size={p.stat().st_size} sha256={h}")

    codes = load_csv(d / "codes.csv")
    langs = {r["ID"]: r for r in load_csv(d / "languages.csv")}
    vals = load_csv(d / "values.csv")

    print("\n  -- Code definitions check (83A, 85A, 87A, 90A, 95A, 96A, 97A) --")
    for param in ("83A", "85A", "87A", "90A", "95A", "96A", "97A"):
        rows = [(r["Number"], r["Name"]) for r in codes if r["Parameter_ID"] == param]
        print(f"    {param}: {rows}")

    # Organize values: by (lang, param)
    by_lp = {}
    dup_count = 0
    src_nonempty = Counter()
    row_count = Counter()
    for r in vals:
        lp = (r["Language_ID"], r["Parameter_ID"])
        if lp in by_lp:
            dup_count += 1
        by_lp[lp] = r
        pid = r["Parameter_ID"]
        row_count[pid] += 1
        if r.get("Source", "").strip():
            src_nonempty[pid] += 1

    print(f"\n  Duplicate (Language_ID, Parameter_ID) keys: {dup_count}")
    print("  Source field counts for combined features:")
    for comb, _, _ in PAIRS:
        print(f"    {comb}: total={row_count[comb]}, nonempty_source={src_nonempty[comb]}")

    all_langs = sorted({lid for lid, _ in by_lp})
    comp_only_pairs = []
    det_orphans = []
    five_forced = []
    five_unforced = []

    print("\n  -- Combined vs Component consistency --")
    for comb, f1, f2 in PAIRS:
        both_match = 0
        both_mismatch = []
        for lid in all_langs:
            rc = by_lp.get((lid, comb))
            r1 = by_lp.get((lid, f1))
            r2 = by_lp.get((lid, f2))
            if r1 is not None and r2 is not None:
                dv = derive_value(comb, int(r1["Value"]), int(r2["Value"]))
                if rc is not None:
                    cv = int(rc["Value"])
                    if dv == cv:
                        both_match += 1
                    else:
                        both_mismatch.append((lid, cv, dv, r1["Value"], r2["Value"]))
                else:
                    comp_only_pairs.append((lid, comb, dv, int(r1["Value"]), int(r2["Value"])))
            elif rc is not None:
                cv = int(rc["Value"])
                v1 = int(r1["Value"]) if r1 else None
                v2 = int(r2["Value"]) if r2 else None
                if cv in (1, 2, 3, 4):
                    det_orphans.append((comb, lid, cv, f1, v1, f2, v2))
                elif cv == 5:
                    present = [x for x in (v1, v2) if x is not None]
                    if any(x not in (1, 2) for x in present):
                        five_forced.append((comb, lid, cv, f1, v1, f2, v2))
                    else:
                        five_unforced.append((comb, lid, cv, f1, v1, f2, v2))
        print(f"    {comb}: both_present_match={both_match}, mismatches={len(both_mismatch)}")
        for m in both_mismatch:
            print(f"      MISMATCH: {m}")

    det_langs = sorted({lid for _, lid, *_ in det_orphans})
    print(f"\n  -- Orphan combined values (1-4, missing component): {len(det_orphans)} rows, {len(det_langs)} languages --")
    by_comb = Counter(x[0] for x in det_orphans)
    print(f"    by feature: {dict(sorted(by_comb.items()))}")
    for comb, lid, cv, f1, v1, f2, v2 in det_orphans:
        lg = langs.get(lid, {})
        print(f"    {comb}={cv}  {lid} ({lg.get('Name','')}, genus={lg.get('Genus','')})  {f1}={v1}  {f2}={v2}")

    print(f"\n  -- Orphan value=5: forced={len(five_forced)}, unforced={len(five_unforced)} --")
    for comb, lid, cv, f1, v1, f2, v2 in five_unforced:
        lg = langs.get(lid, {})
        print(f"    UNFORCED {comb}=5  {lid} ({lg.get('Name','')}, genus={lg.get('Genus','')})  {f1}={v1}  {f2}={v2}")

    comp_only_langs = sorted({lid for lid, *_ in comp_only_pairs})
    print(f"\n  -- Component-only (both present, combined missing): {len(comp_only_pairs)} (lang,feat) pairs, {len(comp_only_langs)} distinct languages --")
    pair_cnt_by_lang = Counter(lid for lid, *_ in comp_only_pairs)
    print(f"    languages with >1 missing combined: { {k: v for k, v in pair_cnt_by_lang.items() if v > 1} }")

    # Genus candidate donors and base rates
    print("\n  -- Same-genus candidate donors & base rates for orphan (1-4) rows --")
    for comb, f1, f2 in PAIRS:
        targets = [x for x in det_orphans if x[0] == comb]
        for _, lid, cv, _, _, _, _ in targets:
            genus = langs[lid]["Genus"]
            # base rate in genus among languages with both components
            both_in_genus = []
            for glid, lg in langs.items():
                if lg["Genus"] != genus:
                    continue
                r1 = by_lp.get((glid, f1))
                r2 = by_lp.get((glid, f2))
                if r1 is not None and r2 is not None:
                    both_in_genus.append((glid, derive_value(comb, int(r1["Value"]), int(r2["Value"]))))
            n_match_base = sum(1 for _, dv in both_in_genus if dv == cv)
            comp_only_in_genus = [
                (glid, langs[glid]["Name"], dv)
                for glid, c, dv, _, _ in comp_only_pairs
                if c == comb and langs[glid]["Genus"] == genus
            ]
            exact_donors = [x for x in comp_only_in_genus if x[2] == cv]
            print(
                f"    {comb}={cv} {lid} (genus={genus}): base_rate={n_match_base}/{len(both_in_genus)}, "
                f"comp_only_in_genus={comp_only_in_genus}, exact_donors={exact_donors}"
            )

    # 81A vs 83A control
    print("\n  -- 81A vs 83A definite conflict check --")
    # 81A: 1=SOV, 2=SVO, 3=VSO, 4=VOS, 5=OVS, 6=OSV, 7=no dominant
    # 83A: 1=OV, 2=VO, 3=no dominant
    ov_81 = {1, 5, 6}
    vo_81 = {2, 3, 4}
    conflicts = []
    for lid in all_langs:
        r81 = by_lp.get((lid, "81A"))
        r83 = by_lp.get((lid, "83A"))
        if r81 and r83:
            v81, v83 = int(r81["Value"]), int(r83["Value"])
            if (v81 in ov_81 and v83 == 2) or (v81 in vo_81 and v83 == 1):
                conflicts.append((lid, langs[lid]["Name"], v81, v83))
    print(f"    conflicts={len(conflicts)}: {conflicts}")

    # Specific split languages inspection
    print("\n  -- Specific languages (bia, brq, gbk, gbs, fni, cea, ngb) --")
    for lid in ("bia", "brq", "gbk", "gbs", "fni", "cea", "ngb"):
        lg_name = langs[lid]["Name"] if lid in langs else "<ABSENT>"
        feats = {}
        for p in ("83A", "85A", "87A", "90A", "95A", "96A", "97A"):
            r = by_lp.get((lid, p))
            if r is not None:
                feats[p] = (r["Value"], r.get("Source", ""))
        total_rows = sum(1 for (l, _) in by_lp if l == lid)
        print(f"    {lid} ({lg_name}, total_feats={total_rows}): {feats}")

    return {(lid, comb) for lid, comb, *_ in comp_only_pairs}, set(det_orphans)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python verify_f6c6.py <wals-root-dir>")
    root = Path(sys.argv[1])
    co_2014, orph_2014 = check_version(root, "v2014")
    co_2020, orph_2020 = check_version(root, "v2020")
    co_20206, orph_20206 = check_version(root, "v2020.6")

    print("\n==================== EXACT SET DIFFS ====================")
    print("comp_only v2014 -> v2020:")
    print("  added:  ", sorted(co_2020 - co_2014))
    print("  removed:", sorted(co_2014 - co_2020))
    print("comp_only v2020 -> v2020.6:")
    print("  added:  ", sorted(co_20206 - co_2020))
    print("  removed:", sorted(co_2020 - co_20206))
    print("det_orphans v2014 -> v2020:")
    print("  added:  ", sorted(orph_2020 - orph_2014))
    print("  removed:", sorted(orph_2014 - orph_2020))
    print("det_orphans v2020 -> v2020.6:")
    print("  added:  ", sorted(orph_20206 - orph_2020))
    print("  removed:", sorted(orph_2020 - orph_20206))


if __name__ == "__main__":
    main()
