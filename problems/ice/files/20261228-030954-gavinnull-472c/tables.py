"""Build the comparison tables from recompute.py output (mine.jsonl) and cross-check against water.py check (wcheck.txt)."""
import json, re, sys
from collections import defaultdict

rows = [json.loads(l) for l in open(sys.argv[1]) if l.startswith("{")]
W = {}
for l in open(sys.argv[2]):
    m = re.match(r"data/(\S+): (\S+)  n = (\d+)  E = (\S+) kJ/mol .*Ih (\d+)  Ic (\d+)  largest group (\d+)", l)
    if m:
        W[m[1]] = (float(m[4]), int(m[7]), int(m[5]), int(m[6]))
print(f"structures: {len(rows)} mine, {len(W)} water.py; models:", dict((k, sum(r['model'] == k for r in rows)) for k in ('tip4p', 'tip4p-2005', 'tip4p-ice')))
de = max(abs(r["E"] - W[r["file"]][0]) for r in rows)
dc = [r["file"] for r in rows if (r["core_default"], r["Ih"], r["Ic"]) != W[r["file"]][1:]]
print(f"max |E_mine - E_water.py(4 dp)| = {de:.2e}; default core/Ih/Ic mismatches: {dc}")
print(f"max shift to rigid {max(r['shift'] for r in rows):.1e} A")
for grp, sel in (("TIP4P (45)", lambda r: r["model"] == "tip4p"), ("TIP4P/2005+Ice (24)", lambda r: r["model"] != "tip4p")):
    s = [r for r in rows if sel(r)]
    print(f"{grp}: max force {max(r['Fmax'] for r in s):.2e}, max torque {max(r['Tmax'] for r in s):.2e}")

print("\nper structure: file, n, E, core default, core strict")
for r in rows:
    print(f"  {r['file']:42s} {r['n']:4d} {r['E']:.6f} {r['core_default']:3d} {r['core_strict']:3d}")

t = [r for r in rows if r["model"] == "tip4p"]
for r in t:
    f = r["file"]
    r["round"] = "r2" if f.startswith("r2/") else "r1"
    r["search"] = "ice" if "-ice" in f else "noice"
    r["chain"] = re.search(r"-([ABCD])-s2", f)[1] if r["round"] == "r2" else None
NS = (140, 150, 155, 160, 165, 170)


def best(sel, key, thr=10):
    no = [r for r in t if sel(r) and r[key] < thr]
    ic = [r for r in t if sel(r) and r[key] >= thr]
    a = min(no, key=lambda r: r["E"]) if no else None
    b = min(ic, key=lambda r: r["E"]) if ic else None
    return a, b


def fmt(a, b):
    return f"{b['E'] - a['E']:+.2f}" if a and b else "—"


print("\nTIP4P table (ice - noice, each structure classified by its own core >= 10)")
print("n | default: noice min | ice min (core d/s) | diff | r2 A/C | r2 B/D | strict: noice min | ice min | diff")
for n in NS:
    a, b = best(lambda r: r["n"] == n, "core_default")
    ac = fmt(*best(lambda r: r["n"] == n and r["chain"] is not None and r["chain"] in "AC", "core_default"))
    bd = fmt(*best(lambda r: r["n"] == n and r["chain"] is not None and r["chain"] in "BD", "core_default"))
    sa, sb = best(lambda r: r["n"] == n, "core_strict")
    print(f"{n} | {a['E']:.4f} ({a['file']}) | " + (f"{b['E']:.4f} ({b['file']}, {b['core_default']}/{b['core_strict']})" if b else "-")
          + f" | {fmt(a, b)} | {ac} | {bd} | {sa['E']:.4f} ({sa['file']}) | " + (f"{sb['E']:.4f} ({sb['file']}, {sb['core_strict']})" if sb else "none") + f" | {fmt(sa, sb)}")

print("\nr2 spread (max - min over chains, per search label)")
for s in ("noice", "ice"):
    out = []
    for n in (140, 150, 155, 160):
        es = [r["E"] for r in t if r["round"] == "r2" and r["n"] == n and r["search"] == s]
        out.append(f"{n}: {max(es) - min(es):.1f} ({len(es)} chains)")
    print(f"  {s}: " + ", ".join(out))
print("r2 same-letter pair diffs (ice search - noice search)")
for n in (140, 150, 155, 160):
    d = {}
    for r in t:
        if r["round"] == "r2" and r["n"] == n:
            d.setdefault(r["chain"], {})[r["search"]] = r["E"]
    print(f"  {n}: " + "/".join(f"{c}:{d[c]['ice'] - d[c]['noice']:+.1f}" if c in d else f"{c}:—" for c in "ABCD"))

print("\nother models (r1 pair relaxed, ice-file - noice-file)")
for mdl in ("tip4p-2005", "tip4p-ice"):
    s = []
    for n in NS:
        e = {("ice" if "-ice-from" in r["file"] else "noice"): r for r in rows if r["model"] == mdl and r["n"] == n}
        s.append(f"{n}: {e['ice']['E'] - e['noice']['E']:+.1f} (cores {e['ice']['core_default']}/{e['noice']['core_default']})")
    print(f"  {mdl}: " + ", ".join(s))

print("\nthreshold variants (default convention)")
for thr in (15, 20):
    print(f"  core >= {thr}: " + ", ".join(f"{n}: {fmt(*best(lambda r: r['n'] == n, 'core_default', thr))}" for n in NS))
