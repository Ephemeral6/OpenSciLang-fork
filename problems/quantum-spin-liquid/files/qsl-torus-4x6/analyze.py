"""Classify the scanned low levels (pure standard library).

usage: python analyze.py scan.json [table.csv]
For each grid point u < 1: ground state, lowest excitation, lowest excited singlet, lowest triplet,
lowest S>=2 level.  Levels within TOL of each other are reported together (degenerate labels).
A block whose kept levels contain no level of the wanted spin is checked to have its top kept level
above the reported one, so the reported level is the true lowest of that spin among all blocks.
For S>=2 a lower bound is reported: per block the lowest kept S>=2 level, or the top kept level if
none is kept; minimum over blocks.  Necessary completeness check: in every block the sum of the
lowest k kept levels (k = 1..NEV) must be concave in u (K is linear in u).
"""
import sys, json

TOL = 1e-8
d = json.load(open(sys.argv[1]))
Lx, Ly, us = d["Lx"], d["Ly"], d["us"]


def kname(mx, my):
    def one(m, L):
        return "0" if m == 0 else ("pi" if 2 * m == L else "%dpi/%d" % (2 * m // __import__("math").gcd(2 * m, L), L // __import__("math").gcd(2 * m, L)))
    return "(%s,%s)" % (one(mx, Lx), one(my, Ly))


def spin(s2):
    S = round((-1 + (1 + 4 * s2) ** 0.5) / 2)
    assert abs(S * (S + 1) - s2) < 1e-6, s2
    return S


def lab(l):
    p = "".join(("+" if v > 0 else "-") for k, v in sorted(l["par"].items()))
    return "S=%d k=%s%s" % (l["S"], kname(l["mx"], l["my"]), (" [" + p + "]") if p else "")


def labset(group):
    return " | ".join(sorted({lab(l) for l in group}))


def lowest_of(levs, blocks_top, St, skip_gs=False):
    cand = [l for l in levs if l["S"] == St and not (skip_gs and l["gs"])]
    best = cand[0]["E"]
    for key, (top, spins) in blocks_top.items():
        if key[2] == (-1) ** St and St not in spins:
            assert top >= best - TOL, ("incomplete block", key, top, best)
    return [l for l in cand if l["E"] < best + TOL]


blocks = d["blocks"]
worst = (-1.0, None)
for b in blocks:
    for k in range(1, len(b["rows"][0]["lev"]) + 1):
        s = [sum(l["E"] for l in r["lev"][:k]) for r in b["rows"]]
        for i in range(1, len(s) - 1):
            dd = s[i - 1] - 2 * s[i] + s[i + 1]
            if dd > worst[0]:
                worst = (dd, (b["mx"], b["my"], b["p"], k, us[i]))
print("concavity: max second difference of partial sums of kept levels: %.2e at %s" % worst)
assert worst[0] < 1e-9, "a block skipped a level"
maxres = 0.0
rows = []
for iu, u in enumerate(us):
    if u >= 1.0:
        continue  # g = infinity: decoupled sublattices, degenerate multiplets mix S; treated separately
    levs, tops = [], {}
    for b in blocks:
        r = b["rows"][iu]
        assert abs(r["u"] - u) < 1e-12
        spins = []
        for l in r["lev"]:
            S = spin(l["S2"])
            assert (-1) ** S == b["p"]
            maxres = max(maxres, l["res"])
            spins.append(S)
            levs.append({"E": l["E"], "S": S, "mx": b["mx"], "my": b["my"], "par": l["par"], "gs": False})
        tops[(b["mx"], b["my"], b["p"])] = (r["lev"][-1]["E"], spins)
    levs.sort(key=lambda l: l["E"])
    levs[0]["gs"] = True
    gs = levs[0]
    assert gs["S"] == 0 and gs["mx"] == 0 and gs["my"] == 0
    assert levs[1]["E"] - gs["E"] > 1e-6
    ex = [l for l in levs[1:] if l["E"] < levs[1]["E"] + TOL]
    s1 = lowest_of(levs, tops, 0, skip_gs=True)
    t1 = lowest_of(levs, tops, 1)
    h1 = [l for l in levs if l["S"] >= 2][:1]
    hb = min(([h1[0]["E"]] if h1 else []) + [top for top, spins in tops.values() if max(spins) < 2])
    rows.append(dict(u=u, gs=gs, ex=ex, s1=s1, t1=t1, h1=h1, hb=hb))

print("max residual |K v - E v| over all kept levels: %.2e" % maxres)
print("ground state: S=0, k=(0,0), nondegenerate at all %d grid points u<1" % len(rows))
print("ground-state reflection parities:", sorted({lab(r["gs"]) for r in rows}))


def gstr(u):
    return "%.5f" % (u / (1 - u))


def changes(title, key):
    print("\n" + title)
    prev = None
    for r in rows:
        L = labset(r[key])
        if L != prev:
            print("  from u=%.3f (g=%s): %s" % (r["u"], gstr(r["u"]), L))
            prev = L


changes("lowest excitation (all spins):", "ex")
changes("lowest triplet:", "t1")
changes("lowest excited singlet:", "s1")
m = min(rows, key=lambda r: r["hb"] - r["ex"][0]["E"])
print("\nmin over grid of [lower bound on lowest S>=2 level] - [lowest excitation]: %.4f at u=%.3f" % (
    m["hb"] - m["ex"][0]["E"], m["u"]))
print("grid points where the lowest S>=2 level itself is kept (bound exact): %d of %d" % (
    sum(1 for r in rows if r["h1"] and r["hb"] == r["h1"][0]["E"]), len(rows)))
win = [r for r in rows if r["s1"][0]["E"] < r["t1"][0]["E"]]
dts = [r["t1"][0]["E"] - r["s1"][0]["E"] for r in win]
print("singlet window on grid: u=%.3f..%.3f (%d points); [lowest triplet] - [lowest excited singlet]:" % (
    win[0]["u"], win[-1]["u"], len(win)))
print("  at window ends %.6f (u=%.3f), %.6f (u=%.3f)" % (dts[0], win[0]["u"], dts[-1], win[-1]["u"]))
for i in range(1, len(win) - 1):
    if dts[i] < dts[i - 1] and dts[i] < dts[i + 1]:
        print("  interior local minimum %.6f at u=%.3f" % (dts[i], win[i]["u"]))
dm = min(rows, key=lambda r: r["ex"][0]["E"] - r["gs"]["E"])
print("min over grid of delta = E1 - E0 (units of K): u=%.3f g=%s delta=%.6f" % (dm["u"], gstr(dm["u"]), dm["ex"][0]["E"] - dm["gs"]["E"]))
if len(sys.argv) > 2:
    with open(sys.argv[2], "w") as f:
        f.write("u,g,E0_K,dS_K,lowest_singlet,dT_K,lowest_triplet,dQ_K_lower_bound,lowest_S>=2_if_exact\n")
        for r in rows:
            e0 = r["gs"]["E"]
            exact = r["h1"] and r["hb"] == r["h1"][0]["E"]
            f.write("%.3f,%.10f,%.12f,%.12f,%s,%.12f,%s,%.12f,%s\n" % (
                r["u"], r["u"] / (1 - r["u"]), e0, r["s1"][0]["E"] - e0, labset(r["s1"]).replace(",", ";"),
                r["t1"][0]["E"] - e0, labset(r["t1"]).replace(",", ";"),
                r["hb"] - e0, lab(r["h1"][0]).replace(",", ";") if exact else ""))
