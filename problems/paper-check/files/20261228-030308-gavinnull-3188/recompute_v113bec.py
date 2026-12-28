"""Independent recomputation of Eq. (1) of Jiang et al., Galaxies 2024, 12, 86,
against NASA "Solar System Temperatures" mean temperatures.

Usage: python recompute_v113bec.py NASA_PAGE.html JPL_APPROX_POS.html
Standard library only. Inputs are parsed from the two pages.
"""
import html
import math
import re
import sys

PLANETS = ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
AU = 149597870700.0


def text_of(fn):
    t = open(fn, encoding="utf-8", errors="replace").read()
    t = html.unescape(re.sub(r"<[^>]+>", " ", t))
    return re.sub(r"\s+", " ", t)


def nasa_temps(fn):
    t = text_of(fn)
    out = {}
    for p in PLANETS:
        m = re.search(p + r": (Minus )?(\d+)°F \((-?\d+)°C\)", t)
        out[p] = (float(m.group(3)), (-1 if m.group(1) else 1) * float(m.group(2)))
    return out


def jpl_a(fn, table=1):
    t = text_of(fn)
    # Table 1 comes first, Table 2a second; take the n-th occurrence of each row
    out = {}
    for p in PLANETS:
        key = "EM Bary" if p == "Earth" else p
        ms = re.findall(re.escape(key) + r" (\d+\.\d{8}) 0\.\d{8}", t)
        out[p] = float(ms[table - 1])
    return out


def model_K(a_au, k=1.13, A=0.306, T=5772.0, R=6.957e8):
    return k * T * (1 - A) ** 0.25 * math.sqrt(R / (2 * a_au * AU))


def hz(k=1.13, A=0.306, T=5772.0, R=6.957e8, off=273.15):
    # d at which Eq. (1) gives the target temperature
    d = lambda TK: R / 2 * (k * T * (1 - A) ** 0.25 / TK) ** 2 / AU
    inner, outer = d(100 + off), d(0 + off)
    return inner, outer, outer - inner, (inner + outer) / 2


def table(obs, a, off=273.15, **kw):
    rows = []
    for p in PLANETS:
        oc, of = obs[p]
        mk = model_K(a[p], **kw)
        mc = mk - off
        ok = oc + off
        rows.append(dict(p=p, oc=oc, of=of, mk=mk, mc=mc,
                         pc=abs(mc - oc) / abs(oc) * 100,
                         pk=abs(mk - ok) / ok * 100,
                         pmodK=abs(mk - ok) / mk * 100,
                         pmodC=abs(mc - oc) / abs(mc) * 100,
                         pF=abs((mc * 9 / 5 + 32) - of) / abs(of) * 100))
    return rows


def rng(rows, key):
    v = [r[key] for r in rows if r["p"] != "Venus"]
    return min(v), max(v)


def main(nasa, jpl):
    obs = nasa_temps(nasa)
    a1 = jpl_a(jpl, 1)
    print("NASA (C, F):", obs)
    print("JPL Table 1 a [au]:", a1)
    rows = table(obs, a1)
    print("\nBaseline: k=1.13 A=0.306 T=5772 K R=6.957e8 m, 273.15, JPL Table 1")
    print("%-8s %6s %8s %8s %8s %8s %8s %8s %8s" % ("planet", "obsC", "modK", "modC", "%C", "%K", "%modK", "%modC", "%F"))
    for r in rows:
        print("%-8s %6.0f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f" % (
            r["p"], r["oc"], r["mk"], r["mc"], r["pc"], r["pk"], r["pmodK"], r["pmodC"], r["pF"]))
    for key in ["pc", "pk", "pmodK", "pmodC", "pF"]:
        lo, hi = rng(rows, key)
        print("  excl. Venus range %-6s: %.4f .. %.4f" % (key, lo, hi))
    lo, hi = rng(rows, "pc")
    print("  Celsius range rounded: %.0f-%.0f ; truncated: %d-%d" % (lo, hi, int(lo), int(hi)))
    v = [r for r in rows if r["p"] == "Venus"][0]
    print("  Venus k to match 464 C: %.4f" % (1.13 * (464 + 273.15) / v["mk"]))
    print("  HZ inner/outer/width/mid [au]: %.4f %.4f %.4f %.4f" % hz())

    print("\nSensitivity (excl. Venus; %C range, %K range, HZ width, mid, Venus k):")
    a2 = jpl_a(jpl, 2)
    cases = [
        ("baseline", a1, {}, 273.15),
        ("T=5778", a1, dict(T=5778.0), 273.15),
        ("T=5780", a1, dict(T=5780.0), 273.15),
        ("R=6.96e8", a1, dict(R=6.96e8), 273.15),
        ("offset 273", a1, {}, 273.0),
        ("JPL Table 2a", a2, {}, 273.15),
        ("Earth a=1 exactly", dict(a1, Earth=1.0), {}, 273.15),
        ("A=0.3", a1, dict(A=0.3), 273.15),
    ]
    for name, a, kw, off in cases:
        rs = table(obs, a, off=off, **kw)
        c, k = rng(rs, "pc"), rng(rs, "pk")
        h = hz(off=off, **kw)
        vk = [r for r in rs if r["p"] == "Venus"][0]
        print("  %-18s C %.2f-%.2f  K %.2f-%.2f  width %.3f mid %.3f  kV %.3f" % (
            name, c[0], c[1], k[0], k[1], h[2], h[3], 1.13 * (464 + off) / vk["mk"]))

    print("\nNegative controls (injected errors):")
    bad = dict(obs, Mars=(65.0, 85.0))
    print("  Mars sign flipped   : %%C range %.2f-%.2f" % rng(table(bad, a1), "pc"))
    print("  k=1.00              : %%C range %.2f-%.2f" % rng(table(obs, a1, k=1.0), "pc"))
    rs = table(obs, {p: x / 1000 for p, x in a1.items()})
    print("  a in au/1000        : %%C range %.2f-%.2f" % rng(rs, "pc"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
