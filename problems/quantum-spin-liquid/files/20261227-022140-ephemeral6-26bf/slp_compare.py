"""Compare own SLP local maxima with the per-class upper bounds printed in qsl-sharp results.txt (read as data)."""
import json, re, sys
res = json.load(open("slp_0.0_0.5_0.55.json"))
txt = open(sys.argv[1], encoding="utf-8").read().split("20g = ")[1:]
bounds, ranges = {}, {}
for blk in txt:
    g = int(blk.split()[0]) / 20
    for m in re.finditer(r"\((\d+), (\d+)\) (\d+) ([0-9.]+)", blk):
        bounds[(g, (int(m[1]), int(m[2])))] = float(m[4])
    rr = re.findall(r"s=([+-]1).*?\n\s+range ([0-9.]+) ([0-9.]+)", blk, re.S)
    rep = re.search(r"maximum \((\d+), (\d+)\)", blk)
    for s, lo, hi in rr:
        ranges[(g, (int(rep[1]), int(rep[2])), int(s))] = (float(lo), float(hi))
print("g     class    mult  sign  own SLP |dJ_r|         original bound / range              own - original")
worst = 0
for r in res:
    g, t, s = r["g"], tuple(r["target"]), r["sign"]
    key = (g, t, s)
    if key in ranges:
        lo, hi = ranges[key]
        print("%.2f  %-8s %d    %+d   %.15e  range [%.15e]      %+.1e   interior %s  active %d" % (g, t, r["mult"], s, r["dJ"], lo, r["dJ"] - lo, r["interior"], r["n_active"]))
    else:
        b = bounds[(g, t)]
        worst = max(worst, r["dJ"] - b)
        print("%.2f  %-8s %d    %+d   %.15e  bound <= %.10e         %s" % (g, t, r["mult"], s, r["dJ"], b, "OK" if r["dJ"] <= b else "EXCEEDS"))
print("max over non-extremal classes of (own - bound):", worst)
print("SLP runs not converged to step < 5e-11 within 12 iterations:", [(r["g"], r["target"], r["sign"], "%.1e" % r["last_step"]) for r in res if not r["last_step"] < 5e-11])
