"""Rebuild the tables of f546 from icecheck_rows.json (own energies and cores)."""
import json
D = json.load(open("icecheck_rows.json"))
rows = D["tip4p"]
sizes = sorted({r["n"] for r in rows})
def best(sel, conv, ice):
    s = sorted((r for r in sel if (r[conv] >= 10) == ice), key=lambda r: r["E"])
    return s[0] if s else None
for conv in ("core4", "strict"):
    print("== convention", conv)
    for n in sizes:
        sel = [r for r in rows if r["n"] == n]
        a, b = best(sel, conv, False), best(sel, conv, True)
        g = {}
        for grp in ("AC", "BD"):
            s2 = [r for r in sel if r["run"] == "r2" and r["chain"] in grp]
            x, y = best(s2, conv, False), best(s2, conv, True)
            g[grp] = "%+.2f" % (y["E"] - x["E"]) if x and y else "n/a"
        print(n, "noice %.4f (%s %s)" % (a["E"], a["run"], a["chain"]) if a else "none",
              "| ice %.4f (%s %s, core4 %d strict %d)" % (b["E"], b["run"], b["chain"], b["core4"], b["strict"]) if b else "| ice none",
              "| diff %+.2f" % (b["E"] - a["E"]) if a and b else "", "| r2 AC", g["AC"], "BD", g["BD"])
print("== r2 spread (max-min) per search kind")
for n in sizes:
    out = []
    for s in ("noice", "ice"):
        e = sorted(r["E"] for r in rows if r["n"] == n and r["run"] == "r2" and r["search"] == s)
        out.append("%s %.1f (%d chains)" % (s, e[-1] - e[0], len(e)) if e else s + " n/a")
    print(n, out)
print("== r2 same chain letter: ice search - noice search")
for n in sizes:
    e = {(r["search"], r["chain"]): r["E"] for r in rows if r["n"] == n and r["run"] == "r2"}
    print(n, " ".join("%s %+.1f" % (c, e[("ice", c)] - e[("noice", c)]) for c in "ABCD" if ("ice", c) in e and ("noice", c) in e))
print("== other models: ice - noice")
for model in ("tip4p-2005", "tip4p-ice"):
    o = {(r["n"], r["search"]): r["E"] for r in D["other"] if r["model"] == model}
    print(model, " ".join("%d:%+.1f" % (n, o[(n, "ice")] - o[(n, "noice")]) for n in sorted({k[0] for k in o})))
print("max |F| over 45 TIP4P structures: %.1e ; max torque %.1e" % (max(r["maxF"] for r in rows), max(r["maxT"] for r in rows)))
print("max |F| over 24 other-model structures: %.1e" % max(r["maxF"] for r in D["other"]))
print("max geometry deviation: OH %.1e A, angle %.1e deg" % (max(r["geom"][0] for r in rows), max(r["geom"][1] for r in rows)))
for f in ("r2/n140-ice-B-s2.xyz", "r2/n140-ice-C-s2.xyz", "r2/n160-noice-B-s2.xyz"):
    r = [x for x in rows if x["file"] == f][0]; print(f, "%.6f" % r["E"])
print([("%.6f" % r["E"]) for r in D["other"] if r["file"] == "tip4p-2005-n150-ice-from-tip4p.xyz"])
