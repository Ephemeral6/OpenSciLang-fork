"""Level tables at fixed g from refine.py output (standard library only).

usage: python tables.py Lx Ly levels.json [direct.log]
Each block level (mx,my,p) stands for all momenta (+-mx,+-my) ("star"); a spin-S level has
(2S+1) x star states and contributes star states to the Sz=0 sector.
"""
import sys, json, math

Lx, Ly = int(sys.argv[1]), int(sys.argv[2])
data = [r for r in json.load(open(sys.argv[3])) if r["kind"] == "levels"]
N = Lx * Ly


def star(mx, my):
    return len({((a * mx) % Lx, (b * my) % Ly) for a in (1, -1) for b in (1, -1)})


def kname(mx, my):
    def one(m, L):
        if m == 0:
            return "0"
        if 2 * m == L:
            return "π"
        q = math.gcd(2 * m, L)
        return "%sπ/%d" % ("" if 2 * m // q == 1 else str(2 * m // q), L // q)
    return "(%s,%s)" % (one(mx, Lx), one(my, Ly))


def spin(s2):
    S = round((-1 + (1 + 4 * s2) ** 0.5) / 2)
    assert abs(S * (S + 1) - s2) < 1e-6
    return S


direct = {}
if len(sys.argv) > 4:
    for line in open(sys.argv[4]):
        if line.startswith("g="):
            g = float(line.split()[0][2:])
            direct[g] = [float(x) for x in line.split("levels")[1].split("maxres")[0].split()]

for r in data:
    g = r["g"]
    lv = r["levels"]
    tops = {}
    for l in lv:
        k = (l["mx"], l["my"], l["p"])
        tops[k] = max(tops.get(k, -1e9), l["E"])
    lv.sort(key=lambda l: l["E"])
    for l in lv:
        l["S"] = spin(l["S2"])
        l["star"] = star(l["mx"], l["my"])
    E0 = lv[0]["E"]
    # completeness: every level below Ecut is kept, Ecut = min over blocks of top kept level
    Ecut = min(tops.values())
    print("\n=== g = %.2f   E0 = %.12f   E0/N = %.12f   max residual %.1e   levels complete below E = %.6f" % (
        g, E0, E0 / N, max(l["res"] for l in lv), Ecut))
    print("| # | E (total) | E - E0 | S | k | mirror parities | spatial mult. | total mult. |")
    print("|---|---:|---:|---:|---|---|---:|---:|")
    n = 0
    for l in lv:
        if l["E"] > Ecut + 1e-9:
            break
        n += 1
        par = l["par"] or {}
        ps = " ".join(("σ%s%s" % (k[1], "+" if par[k] > 0 else "−")) for k in ("sx", "sy") if k in par)
        print("| %d | %.10f | %.10f | %d | %s | %s | %d | %d |" % (n, l["E"], l["E"] - E0, l["S"], kname(l["mx"], l["my"]),
              ps or "—", l["star"], l["star"] * (2 * l["S"] + 1)))
        if n >= 14:
            break
    trip = [l for l in lv if l["S"] == 1][0]
    sing_below = sum(l["star"] for l in lv[1:] if l["S"] == 0 and l["E"] < trip["E"])
    assert trip["E"] <= Ecut + 1e-9
    print("lowest triplet: E-E0 = %.12f at k=%s; excited singlet states below it (with spatial multiplicity): %d" % (
        trip["E"] - E0, kname(trip["mx"], trip["my"]), sing_below))
    s1 = [l for l in lv[1:] if l["S"] == 0][0]
    print("lowest excited singlet: E-E0 = %.12f at k=%s" % (s1["E"] - E0, kname(s1["mx"], s1["my"])))
    sz0 = sorted(x for l in lv for x in [l["E"]] * l["star"])
    if g in direct:
        dv = direct[g]
        m = len(dv)
        assert sz0[m - 1] <= Ecut + 1e-9
        diff = max(abs(a - b) for a, b in zip(sz0[:m], dv))
        print("no-symmetry Sz=0 check, lowest %d states: max |difference| = %.2e" % (m, diff))
