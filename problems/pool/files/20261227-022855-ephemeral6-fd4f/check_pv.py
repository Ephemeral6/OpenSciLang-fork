"""Independent recheck of verify-7-pv-yield against Krauter & Bendfeld, Energies 2024, 17, 5551.

Usage: python -I check_pv.py ARTICLE.html ARTICLE.pdf
HTML: https://www.mdpi.com/1996-1073/17/22/5551/htm ; PDF: https://www.mdpi.com/1996-1073/17/22/5551/pdf
Needs PyMuPDF only for the PDF page checks.
"""
import html
import re
import sys

sys.stdout.reconfigure(encoding="utf-8")


def tables(src):
    out = []
    for t in re.findall(r"<table.*?</table>", src, re.S):
        rows = []
        for r in re.findall(r"<tr.*?</tr>", t, re.S):
            cells = [html.unescape(re.sub(r"<[^>]+>", "", c)).strip()
                     for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, re.S)]
            rows.append(cells)
        out.append(rows)
    return out


def num(s):
    s = s.replace("\u2212", "-").replace("\u00b1", "").replace("+", "")
    return float(s)


def coeff_table(src, first_type):
    for t in tables(src):
        if t and t[0][:1] == ["Manufacturer"] and len(t) > 1 and t[1][1].startswith(first_type):
            return [(r[0], r[1], num(r[2]), num(r[3])) for r in t[1:]]
    raise SystemExit("table not found")


# values as listed in verify-7-pv-yield (a stored x100)
V7_A = [320, 390, 295, 312, 188, 312, 368, 198, 323, 319, 325, 364, 381, 314, 289, 270, 316, 275]
V7_B = [63, 112, 255, 112, 62, 92, 90, 38, 110, 168, 133, 296, 142, 154, 181, 276, 190, 172]


def compare(rows):
    a = [round(r[2] * 100) for r in rows]
    b = [round(r[3]) for r in rows]
    return a == V7_A and b == V7_B


def y(a, b, x):
    return a * x + b


def scale_err(s, l, x):
    return 100 * ((360 / 215) * y(*s, x) / y(*l, x) - 1)


def analyse(rows, swap=False):
    f = (lambda a, b, x: (x - b) / a) if swap else y
    res = {}
    for x in (500, 1000):
        v = [f(r[2], r[3], x) for r in rows]
        res[x] = (min(v), max(v), sum(t > x for t in v))
    return res


def main():
    src = open(sys.argv[1], encoding="utf-8").read()
    t3 = coeff_table(src, "DS-L")
    t4 = coeff_table(src, "DS-S")
    print("Table 3 rows:", len(t3))
    for r in t3:
        print("  ", r)
    print("Table 4 rows:", len(t4))
    for r in t4:
        print("  ", r)
    ok = compare(t4)
    print("Table 4 == verify-7 arrays:", ok)

    # text: direction of regression
    txt = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.sub(r"<script.*?</script>", " ", src, flags=re.S))))
    for key in ["actual daily average yield (y) against the reference yield (x)",
                "The daily reference yield ( x -axis)", "The reference yield ( x -axis)",
                "trivial coefficients a = 1 and b = 0"]:
        print("text contains:", repr(key), key in txt)

    a = [r[2] for r in t4]
    b = [r[3] for r in t4]
    print("a range", min(a), max(a), "b range", min(b), max(b))
    fwd = analyse(t4)
    inv = analyse(t4, swap=True)
    for x in (500, 1000):
        print(f"x={x}: forward min {fwd[x][0]:.2f} max {fwd[x][1]:.2f} n(y>x)={fwd[x][2]}/18 ; "
              f"inverse min {inv[x][0]:.4f} max {inv[x][1]:.4f} n(>x)={inv[x][2]}/18")
    print("rounding bound 0.005x+0.5:", [0.005 * x + 0.5 for x in (500, 1000)])
    print("DS-S x=1000:", y(3.20, 63, 1000), (3263 - 63) / 3.20, "swapped-variable y:", (1000 - 63) / 3.20)

    pick = {}
    for r in t4:
        pick[(r[1].split("(")[0].strip(), r[1].split("(")[1])] = (r[2], r[3])
    pairs = {
        "Deye Sun 600 G3": (pick[("Sun 600 G3", "2 × 215 Wp)")], pick[("Sun 600 G3", "2 × 360 Wp)")]),
        "Envertech EVT 560": (pick[("EVT 560", "2 × 215 Wp)")], pick[("EVT 560", "2 × 360 Wp)")]),
    }
    reported = {"Deye Sun 600 G3": (3.420, 1.123), "Envertech EVT 560": (-7.948, 1.654)}
    for name, (s, l) in pairs.items():
        e = [scale_err(s, l, x) for x in (110, 1510)]
        match = all(abs(e[i] - reported[name][i]) < 0.0005 for i in range(2))
        print(f"{name}: s={s} l={l} y215(110)={y(*s,110):.4f} y360(110)={y(*l,110):.4f} "
              f"err110={e[0]:+.4f}% err1510={e[1]:+.4f}% matches verify-7: {match}")
    return t4, pairs, reported


def pdf_checks(path, t4):
    import pymupdf
    d = pymupdf.open(path)
    print("PDF pages:", len(d))
    for i, p in enumerate(d):
        t = p.get_text()
        hits = [k for k in ["4. Universal Yield", "Table 3.", "Table 4.", "Table 4. Cont", "Figure 10.", "Figure 11."] if k in t]
        if hits:
            print(f"  page {i+1}: {hits}")
    flat = " ".join(re.sub(r"\s+", " ", d[k].get_text()) for k in (9, 10))
    found = 0
    for r in t4:
        typ = r[1].split("(")[0].strip()
        mod = r[1].split("(")[1].rstrip(")")
        pat = (re.escape(typ).replace("–", "[-–]") + r" \(" + re.escape(mod) + r"\) "
               + re.escape(f"{r[2]:.2f}") + r" \+" + f"{int(r[3])}" + r"\b")
        if re.search(pat, flat):
            found += 1
        else:
            print("  not found on PDF pp.10-11:", typ, mod, r[2], r[3])
    print("Table 4 rows matched in PDF pp.10-11 text (of 18):", found)
    neg = re.search(r"Sun 600 G3 \(2 × 360 Wp\) 3\.12 \+29\b", flat)
    print("negative control: injected 'Sun 600 G3 (2x360) 3.12 +29' found in PDF?", bool(neg), "(expect False)")


if __name__ == "__main__":
    t4, pairs, reported = main()
    if len(sys.argv) > 2:
        pdf_checks(sys.argv[2], t4)

    print("\n--- negative controls ---")
    # (i) swapped direction flips the y>x conclusion
    inv = analyse(t4, swap=True)
    print("(i) swapped direction: n(>x) at 500,1000 =", inv[500][2], inv[1000][2], "(expect 0, forward gives 18)")
    # (ii) injected wrong coefficient
    s, l = pairs["Deye Sun 600 G3"]
    bad = (l[0], 29.0)
    e = scale_err(s, bad, 110)
    print(f"(ii) Deye 360 b=+29 injected: err110={e:+.4f}% detected={abs(e-3.420)>=0.0005}")
    # (iii) altered extracted row fails comparison
    t4bad = list(t4)
    t4bad[5] = (t4bad[5][0], t4bad[5][1], 3.21, t4bad[5][3])
    print("(iii) altered row passes comparison?", compare(t4bad), "(expect False)")
