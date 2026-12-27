"""Independent check: WALS CLDF combined word-order features 95A/96A/97A vs components.

Usage: python wals_combined_check.py DATA_DIR [TAG]
DATA_DIR holds values.csv and languages.csv of the given tag (default v2020.6); missing
files are downloaded from https://raw.githubusercontent.com/cldf-datasets/wals/TAG/cldf/
(standard library only; raw.githubusercontent.com sometimes answers 503, just retry).
Existing files are not re-downloaded, so use a separate DATA_DIR for each tag.
"""
import csv
import sys
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

d = Path(sys.argv[1])
tag = sys.argv[2] if len(sys.argv) > 2 else "v2020.6"
d.mkdir(parents=True, exist_ok=True)
for f in ("values.csv", "languages.csv"):
    if not (d / f).exists():
        url = f"https://raw.githubusercontent.com/cldf-datasets/wals/{tag}/cldf/{f}"
        (d / f).write_bytes(urllib.request.urlopen(url, timeout=200).read())
vals = defaultdict(dict)   # lang -> param -> value(str)
rows = {}
for r in csv.DictReader(open(d / "values.csv", encoding="utf-8")):
    vals[r["Language_ID"]][r["Parameter_ID"]] = r["Value"]
    rows[(r["Language_ID"], r["Parameter_ID"])] = r
langs = {r["ID"]: r for r in csv.DictReader(open(d / "languages.csv", encoding="utf-8"))}

# combined feature -> (second component, (83A, component) -> combined value); anything else -> 5
# 83A: 1 OV, 2 VO; 85A: 1 Postp, 2 Prep; 87A: 1 AdjN, 2 NAdj; 90A: 1 NRel, 2 RelN
COMB = {
    "95A": ("85A", {("1", "1"): "1", ("1", "2"): "2", ("2", "1"): "3", ("2", "2"): "4"}),
    "96A": ("90A", {("1", "2"): "1", ("1", "1"): "2", ("2", "2"): "3", ("2", "1"): "4"}),
    "97A": ("87A", {("1", "1"): "1", ("1", "2"): "2", ("2", "1"): "3", ("2", "2"): "4"}),
}


def derive(lv, comb):
    other, table = COMB[comb]
    a, b = lv.get("83A"), lv.get(other)
    if a is None or b is None:
        return None
    return table.get((a, b), "5")


print("languages:", len(langs), "value rows:", len(rows))
missing = []
for comb, (other, _) in COMB.items():
    c = Counter()
    for lid, lv in vals.items():
        if comb not in lv:
            if "83A" in lv and other in lv:
                c["components present, combined absent"] += 1
            continue
        c["combined present"] += 1
        miss = [p for p in ("83A", other) if p not in lv]
        if miss:
            c["combined present, component missing"] += 1
            missing.append((lid, comb, lv[comb], miss))
        else:
            der = derive(lv, comb)
            c["both present, derived==combined" if der == lv[comb] else "both present, derived!=combined"] += 1
    print(comb, dict(c))

print("\nRows with combined value but missing component(s):", len(missing),
      "languages:", len({m[0] for m in missing}))


def kind(lid, comb, v, miss):
    """definite: value 1-4; forced-other: value 5 and a present component is not 1/2
    (so 'Other' follows whatever the missing one is); unforced-other: value 5 otherwise."""
    if v != "5":
        return "definite (1-4)"
    other = COMB[comb][0]
    present = [vals[lid][p] for p in ("83A", other) if p not in miss]
    return "forced-other (5)" if any(x not in ("1", "2") for x in present) else "unforced-other (5)"


kc = Counter(kind(*m) for m in missing)
print("by kind:", dict(kc))
for k in kc:
    sel = [m for m in missing if kind(*m) == k]
    print(f"  {k}: rows={len(sel)} languages={len({m[0] for m in sel})} by feature={dict(Counter(m[1] for m in sel))}")
print("\nDefinite rows, with 'split signature' donors: same genus, components present,"
      " derived value == orphan value, and donor's OWN combined value absent")
for lid, comb, v, miss in sorted(missing):
    if kind(lid, comb, v, miss) != "definite (1-4)":
        continue
    L = langs[lid]
    have = {p: vals[lid].get(p) for p in ("83A", "85A", "87A", "90A")}
    print(f"  {lid} {L['Name']!r} glotto={L['Glottocode']} iso={L['ISO639P3code']} genus={L['Genus']} "
          f"{comb}={v} missing={miss} have={have} source={rows[(lid, comb)]['Source']!r}")
    same = [(oid, derive(olv, comb), olv.get(comb)) for oid, olv in vals.items()
            if oid != lid and langs[oid]["Genus"] == L["Genus"] and derive(olv, comb) is not None]
    nmatch = sum(1 for _, der, _ in same if der == v)
    print(f"     genus base rate: {nmatch}/{len(same)} genus languages with both components derive {comb}={v}")
    for oid, der, own in same:
        if der == v and own is None:
            O = langs[oid]
            print(f"     donor-signature: {oid} {O['Name']!r} glotto={O['Glottocode']} iso={O['ISO639P3code']} "
                  f"83A={vals[oid].get('83A')} {COMB[comb][0]}={vals[oid].get(COMB[comb][0])} "
                  f"src83A={rows.get((oid, '83A'), {}).get('Source')!r}")
    n_sig_any = sum(1 for oid, olv in vals.items() if oid != lid and langs[oid]["Genus"] == L["Genus"]
                    and derive(olv, comb) is not None and olv.get(comb) is None)
    print(f"     genus languages with components but no {comb} (any derived value): {n_sig_any}")

pairs = [(lid, comb) for lid, lv in vals.items() for comb, (other, _) in COMB.items()
         if comb not in lv and "83A" in lv and other in lv]
print(f"\nComponents present but combined absent: {len(pairs)} (language, feature) pairs,"
      f" {len({p[0] for p in pairs})} distinct languages")
src = Counter((p, rows[(l, p)]["Source"] == "") for (l, p) in rows if p in COMB)
print("Source field empty for combined rows:", {p: src[(p, True)] for p in COMB},
      "non-empty:", {p: src[(p, False)] for p in COMB})
SOV2OV = {"1": "1", "5": "1", "6": "1", "2": "2", "3": "2", "4": "2"}
ctrl = [(l, lv["81A"], lv["83A"]) for l, lv in vals.items() if lv.get("81A") in SOV2OV
        and lv.get("83A") in ("1", "2") and SOV2OV[lv["81A"]] != lv["83A"]]
print("Control 81A vs 83A determinate conflicts:", ctrl)
print("Affected languages, all 83A/85A/87A/90A/95A/96A/97A rows (value, source):")
for lid in ("bia", "brq", "gbk", "gbs", "fni", "cea", "ngb"):
    if lid in vals:
        print(f"  {lid}:", {p: (vals[lid][p], rows[(lid, p)]['Source'])
                            for p in ("83A", "85A", "87A", "90A", "95A", "96A", "97A") if p in vals[lid]})

print("\nUnforced-other rows (value 5 although the present component is 1 or 2):")
for lid, comb, v, miss in sorted(missing):
    if kind(lid, comb, v, miss) != "unforced-other (5)":
        continue
    L = langs[lid]
    have = {p: vals[lid].get(p) for p in ("83A", "85A", "87A", "90A")}
    print(f"  {lid} {L['Name']!r} {comb}={v} missing={miss} have={have}")
