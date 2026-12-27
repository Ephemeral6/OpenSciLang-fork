"""Extra (not a claim of the original record): ice - no-ice with core thresholds 10/15/20 (default convention)."""
import json
rows = json.load(open("icecheck_rows.json"))["tip4p"]
for T in (10, 15, 20):
    out = []
    for n in sorted({r["n"] for r in rows}):
        sel = [r for r in rows if r["n"] == n]
        a = min((r["E"] for r in sel if r["core4"] < T), default=None)
        b = min((r["E"] for r in sel if r["core4"] >= T), default=None)
        out.append("%d:%s" % (n, "%+.2f" % (b - a) if a is not None and b is not None else "n/a"))
    print("core>=%d" % T, " ".join(out))
