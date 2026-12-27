"""Independent recomputation for record 20261226-102204-gavinnull-5730.

Usage: python check_5730.py NASA_PAGE.html JPL_APPROX_POS.html
  NASA_PAGE.html : https://science.nasa.gov/resource/solar-system-temperatures/
                   (current page or the 2024-07-18 Wayback copy, decompressed)
  JPL_APPROX_POS.html : https://ssd.jpl.nasa.gov/planets/approx_pos.html
Standard library only. Inputs are parsed from the two files; the paper's
constants (A = 0.306, k = 1.13, Eq. 1) are typed in from the PDF.
"""
import math
import re
import sys

AU = 149597870700.0
PLANETS = ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]


def nasa_temps(path):
    t = open(path, encoding="utf-8", errors="replace").read()
    x = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", t))
    out = {}
    for p in PLANETS:
        m = re.search(p + r": (Minus )?(\d+)°F \((-?\d+)°C\)", x)
        f = int(m.group(2)) * (-1 if m.group(1) else 1)
        out[p] = (int(m.group(3)), f)
    return out


def jpl_a(path):
    x = re.sub(r"<[^>]+>", "", open(path, encoding="utf-8").read())
    blk = x[x.find("Table 1"):x.find("Table 2a")]
    out = {}
    for p, key in zip(PLANETS, ["Mercury", "Venus", "EM Bary", "Mars", "Jupiter", "Saturn",
                                "Uranus", "Neptune"]):
        m = re.search(r"^" + re.escape(key) + r"\s+(-?\d+\.\d+)", blk, re.M)
        out[p] = float(m.group(1))
    return out


def model_K(a_au, k=1.13, A=0.306, T=5772.0, R=6.957e8, au=AU):
    return k * T * (1 - A) ** 0.25 * math.sqrt(R / (2 * a_au * au))


def table(temps, a, offset=273.15, **kw):
    rows = {}
    for p in PLANETS:
        c, f = temps[p]
        M = model_K(a[p], **kw)
        obsK = c + offset
        D = abs(M - obsK)
        rows[p] = dict(Mc=M - offset, D=D, pc=100 * D / abs(c), pk=100 * D / obsK,
                       pmk=100 * D / M, pmc=100 * D / abs(M - offset),
                       pf=100 * 1.8 * D / abs(f))
    return rows


def rng(rows, key, drop=("Venus",)):
    v = {p: r[key] for p, r in rows.items() if p not in drop}
    lo = min(v, key=v.get)
    hi = max(v, key=v.get)
    return v[lo], lo, v[hi], hi


def hz(**kw):
    M1 = model_K(1.0, **kw)
    inner = (M1 / 373.15) ** 2
    outer = (M1 / 273.15) ** 2
    return inner, outer, outer - inner, (inner + outer) / 2


def reproduces_6_37(rows):
    lo, _, hi, _ = rng(rows, "pc")
    return math.floor(lo) == 6 and math.floor(hi) == 37


def main(nasa, jpl):
    temps = nasa_temps(nasa)
    a = jpl_a(jpl)
    print("NASA mean temperatures (C, F):", temps)
    print("JPL Table 1 a (au):", a)
    rows = table(temps, a)
    print("\nplanet    model_C     D_K   %|C|_denom  %K_denom")
    for p in PLANETS:
        r = rows[p]
        print(f"{p:8s} {r['Mc']:8.2f} {r['D']:8.3f} {r['pc']:10.4f} {r['pk']:9.4f}")
    lo, plo, hi, phi = rng(rows, "pc")
    print(f"\nexcl. Venus, |C| denominator: {lo:.4f} ({plo}) .. {hi:.4f} ({phi});"
          f" truncated {math.floor(lo)}-{math.floor(hi)}, rounded {round(lo)}-{round(hi)}")
    lo, plo, hi, phi = rng(rows, "pk")
    print(f"excl. Venus, K denominator:  {lo:.4f} ({plo}) .. {hi:.4f} ({phi})")
    lo2 = rng(rows, "pk", drop=("Venus", "Earth"))
    print(f"excl. Venus+Earth, K denominator min: {lo2[0]:.4f} ({lo2[1]})")
    for key, name in (("pmk", "model K"), ("pmc", "|model C|"), ("pf", "|NASA F| with D in F")):
        l, _, h, _ = rng(rows, key)
        print(f"excl. Venus, {name} denominator: {l:.2f} .. {h:.2f}")

    i, o, w, m = hz()
    print(f"\nHZ (1 au model, 373.15/273.15 K): inner {i:.5f} outer {o:.5f} width {w:.5f} mid {m:.5f}")
    print(f"positive control Earth: model {rows['Earth']['Mc']:.2f} C vs NASA {temps['Earth'][0]} C")
    kE = (temps["Earth"][0] + 273.15) / model_K(a["Earth"], k=1.0)
    print(f"k making Earth exact: {kE:.4f}")

    print("\nSensitivity (T, R) -> |C| range, K range (excl. Venus)")
    kr = []
    for T in (5770.0, 5772.0, 5778.0, 5780.0):
        for R in (6.957e8, 6.96e8):
            rr = table(temps, a, T=T, R=R)
            l, pl, h, ph = rng(rr, "pc")
            kl, kpl, kh, kph = rng(rr, "pk")
            kr.append((kl, kh))
            print(f"T={T:.0f} R={R:.4g}: |C| {l:.3f}({pl})-{h:.3f}({ph}) round {round(l)}-{round(h)}"
                  f" trunc {math.floor(l)}-{math.floor(h)} | K {kl:.3f}({kpl})-{kh:.3f}({kph})")
    print(f"K lower over 8 sets: {min(x[0] for x in kr):.2f}-{max(x[0] for x in kr):.2f};"
          f" K upper: {min(x[1] for x in kr):.2f}-{max(x[1] for x in kr):.2f}")

    print("\nVenus k (Eq. 1 = NASA 464 C)")
    MV1 = model_K(a["Venus"], k=1.0)
    kV = (464 + 273.15) / MV1
    print(f"A=0.306: k={kV:.4f}")
    for A in (0.70, 0.75, 0.76, 0.77):
        print(f"A={A}: k={(464 + 273.15) / model_K(a['Venus'], k=1.0, A=A):.4f}")
    # albedo that gives k = 3.17 exactly
    Aneed = 1 - ((464 + 273.15) / (3.17 * model_K(a["Venus"], k=1.0, A=0.0))) ** 4
    print(f"albedo giving k=3.17: A={Aneed:.4f}")
    # k=3.17 at A=0.306 gives what temperature?
    print(f"k=3.17, A=0.306: model Venus {model_K(a['Venus'], k=3.17) - 273.15:.1f} C")

    print("\nNegative controls (error injection): does '6-37 (truncated)' still appear?")
    base = reproduces_6_37(rows)
    print("baseline reproduces 6-37:", base)
    t2 = dict(temps)
    t2["Mars"] = (65, 85)
    cases = {
        "Mars sign flipped (+65 C)": table(t2, a),
        "distance in km treated as m (au=1.495978707e8)": table(temps, a, au=AU / 1000),
        "k = 1.00": table(temps, a, k=1.0),
        "Kelvin offset 273 instead of 273.15 (tolerance test)": table(temps, a, offset=273.0),
    }
    for name, rr in cases.items():
        l, pl, h, ph = rng(rr, "pc")
        rep = reproduces_6_37(rr)
        print(f"{name}: |C| {l:.3f}({pl})-{h:.3f}({ph}) -> reproduces 6-37: {rep}"
              f" -> {'not detected' if rep else 'DETECTED'}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
