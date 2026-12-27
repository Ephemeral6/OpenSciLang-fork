"""Check every printed (M_par, M_perp, M) triple of arXiv:2108.03482v2 Tables VI-VIII
(= PRD 104, 074013 Tables V-VII) against Eqs. (37)-(39), (43) and the transverse spectrum.
Usage: python -I eq43_check.py A.TXT     (A.TXT = `pdftotext -layout` of the arXiv v2 PDF)
       python -I eq43_check.py --control
Standard library only. Parameters from Table II of arXiv v2 (sigma = 0.12 GeV).
"""
import re, sys, itertools
from math import sqrt

SIGMA = 0.120
# block: (kappa, mandatory quarks, optional light-flavour masses, how many optional quarks)
BLOCKS = {
    "light": (0.523, [], {"q": 0.046, "s": 0.357}, (2, 3, 4)),
    "1c": (0.580, [1.470], {"q": 0.330, "s": 0.500}, (1, 2, 3)),
    "1b": (1.000, [4.670], {"q": 0.330, "s": 0.500}, (1, 2, 3)),
    "2c": (0.600, [1.470, 1.470], {"q": 0.330}, (0, 1, 2)),
    "2b": (1.070, [4.670, 4.670], {"q": 0.330}, (0, 1, 2)),
}

def msums(block):
    kappa, must, opt, ns = BLOCKS[block]
    out = {}
    for n in ns:
        for combo in itertools.combinations_with_replacement(sorted(opt), n):
            out["".join(combo) or "-"] = sum(must) + sum(opt[c] for c in combo)
    return out

def mpar(msum, n):  # Eq. (43), GeV
    return sqrt(SIGMA * msum * (2 * n + 1) + SIGMA ** 2 * n * (n + 1) + msum ** 2)

def allowed_par(block, nmax=8):
    return {(k, n): 1000 * mpar(m, n) for k, m in msums(block).items() for n in range(nmax + 1)}

def allowed_perp(block, jmax=12):
    kappa = BLOCKS[block][0]
    return {j: 1000 * kappa * sqrt(2 * j) for j in range(jmax + 1)}   # M_perp^2 = 4 kappa^2 (n+L+S/2) = 2 kappa^2 j

def check(block, a, b, c, tol=1.0):
    par = [key for key, v in allowed_par(block).items() if abs(round(v) - a) <= tol]
    perp = [j for j, v in allowed_perp(block).items() if abs(round(v) - b) <= tol]
    sumok = abs(sqrt(a * a + b * b) - c) <= 1.5
    return par, perp, sumok

def extract(path):
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    cap = {t: next(i for i, l in enumerate(lines) if l.startswith(f"TABLE {t}.")) for t in ("V", "VI", "VII", "VIII")}
    trip = re.compile(r"(?<![\d(.])(\d{2,5}) (\d{1,4}) (\d{2,5})(?![\d).])")
    rows = []
    def scan(i0, i1, label_fn):
        for i in range(i0, i1):
            for m in trip.finditer(lines[i]):
                a, b, c = map(int, m.groups())
                if c >= a and c >= b:
                    rows.append((label_fn(i, lines), i + 1, a, b, c))
    # Table VI: from the header line after TABLE V caption to TABLE VI caption
    hdr6 = next(i for i in range(cap["V"], cap["VI"]) if "Meson" in lines[i] and "Baryon" in lines[i])
    scan(hdr6, cap["VI"], lambda i, L: "light")
    hdr7 = cap["VI"] + 1
    bstart = next(i for i in range(hdr7, cap["VII"]) if re.search(r"\b5060 0 5060\b", lines[i]))
    scan(hdr7, cap["VII"], lambda i, L: "1c" if i < bstart else "1b")
    bbstart = next(i for i in range(cap["VII"], cap["VIII"]) if re.search(r"\b9400 0 9400\b", lines[i]))
    scan(cap["VII"] + 1, cap["VIII"], lambda i, L: "2c" if i < bbstart else "2b")
    return rows

def report(rows):
    seen, bad = set(), []
    for blk, ln, a, b, c in rows:
        key = (blk, a, b, c)
        if key in seen: continue
        seen.add(key)
        par, perp, sumok = check(blk, a, b, c)
        if not (par and perp and sumok):
            bad.append((blk, ln, a, b, c, par, perp, sumok))
    print(f"distinct printed triples: {len(seen)}; failing: {len(bad)}")
    for blk, ln, a, b, c, par, perp, sumok in bad:
        print(f"  FAIL block {blk} (txt line {ln}): M_par={a} M_perp={b} M={c} | M_par fits {par or 'none'}; M_perp j {perp or 'none'}; sqrt sum {sqrt(a*a+b*b):.1f} {'ok' if sumok else 'MISMATCH'}")
    return seen, bad

def diagnose():
    print("-- diagnostics for the two failing rows --")
    # nearest Eq. (43) values around 5597 in the 1b block
    near = sorted(((abs(v - 5597), k, round(v, 1)) for k, v in allowed_par("1b").items()))[:4]
    print("  closest 1b M_par to 5597:", near)
    print("  bqs (m=5.500): n=0", round(1000 * mpar(5.5, 0), 1), " n=1", round(1000 * mpar(5.5, 1), 1))
    print("  5560 with 2000:", round(sqrt(5560**2 + 2000**2), 1), "(printed M 5908)")
    print("  5597 with 2000:", round(sqrt(5597**2 + 2000**2), 1))
    print("  Y(2S): sqrt(9640^2+1513^2) =", round(sqrt(9640**2 + 1513**2), 1), "; needed M_perp for M=9990:", round(sqrt(9990**2 - 9640**2), 1))
    print("  kappa*sqrt(2j) for 2b, j=1..4:", [round(1070 * sqrt(2 * j), 1) for j in range(1, 5)])
    print("  Eq. (44) kappa^2/(2 m_Q): cc", round(0.6**2 / (2 * 1.47), 4), " bb", round(1.07**2 / (2 * 4.67), 4), " vs sigma 0.12")

def control():
    # positive control: generate rows from the formulas themselves; all must pass
    rows = []
    for blk in BLOCKS:
        for (k, n), v in list(allowed_par(blk).items())[::7]:
            for j in (0, 1, 3):
                b = allowed_perp(blk)[j]
                rows.append((blk, 0, round(v), round(b), round(sqrt(v * v + b * b))))
    seen, bad = report(rows)
    print("positive control passes:", len(bad) == 0)
    # negative controls: perturb one column by 15 MeV / swap M_perp to a forbidden value
    neg = [("1b", 0, 5180 + 15, 2000, 5552), ("2b", 0, 9640, 1513 + 40, 9990), ("light", 0, 387, 1046, 1115 + 20)]
    seen, bad = report(neg)
    print("negative controls all flagged:", len(bad) == len(neg))

if __name__ == "__main__":
    if sys.argv[1:] == ["--control"]:
        control()
    else:
        rows = extract(sys.argv[1])
        report(rows)
        diagnose()
