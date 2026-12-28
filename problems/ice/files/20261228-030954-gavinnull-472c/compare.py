"""Compare my per-structure results with f546 analysis.txt and the reviewed record's all_out.txt (both parsed as data)."""
import json, re, sys

mine = {r["file"]: r for r in (json.loads(l) for l in open(sys.argv[1]) if l.startswith("{"))}
pat = re.compile(r"E=(\S+) core4=(\d+)(?: strict=(\d+))?.*?(\S+\.xyz)$")


def parse(path):
    out = {}
    for l in open(path, encoding="utf-8"):
        m = pat.search(l.strip())
        if m:
            out[m[4]] = (float(m[1]), int(m[2]), None if m[3] is None else int(m[3]))
    return out


for name, path in (("f546 analysis.txt", sys.argv[2]), ("reviewed all_out.txt", sys.argv[3])):
    other = parse(path)
    de = {f: abs(mine[f]["E"] - v[0]) for f, v in other.items()}
    worst = sorted(de.items(), key=lambda x: -x[1])[:5]
    bad = [f for f, v in other.items() if v[1] != mine[f]["core_default"] or (v[2] is not None and v[2] != mine[f]["core_strict"])]
    print(f"{name}: {len(other)} structures; max |dE| (mine rigidified vs printed 4 dp) = {max(de.values()):.2e}; "
          f">5e-5: {[(f, round(d, 6)) for f, d in worst if d > 5e-5]}; core mismatches: {bad}; strict compared: {sum(v[2] is not None for v in other.values())}")
