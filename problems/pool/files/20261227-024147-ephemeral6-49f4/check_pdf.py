"""Read Steidl et al. (2025) TC 19, 645-661 PDF and re-check printed statements.

Usage: python -I -B check_pdf.py tc-19-645-2025.pdf
Needs PyMuPDF (pymupdf). Reads the PDF as data only.
"""
import sys
from fractions import Fraction as F
import pymupdf

sys.stdout.reconfigure(encoding="utf-8")
doc = pymupdf.open(sys.argv[1])
print("pages:", doc.page_count)

def find(pats):
    for i, p in enumerate(doc):
        for ln in p.get_text().splitlines():
            if any(k in ln for k in pats):
                print(f"  PDF p{i+1}: {ln}")

print("[1] quoted lines")
find(["v ≤vs", "≤vs", "which lies between", "llower = 0.7", "if ¯v", "Therefore, we calculate",
      "10 yrm", "up to 0.9", "of 36 %", "0.58 %", "below 5 %", "variance", "of 10.0"])

def num(t):
    t = t.replace("−", "-")
    try:
        return F(t)
    except ValueError:
        return None

def table_rows(page, ylo, yhi, cols):
    """Group numeric words into (row label, column) by coordinates.
    Rows: label y; a number belongs to the nearest row label within 3 pt.
    Columns: given x centres; nearest within 12 pt."""
    ws = page.get_text("words")
    labels = [(w[1], w[4]) for w in ws if ylo <= w[1] <= yhi and (w[4].startswith("RGI60") or w[4] == "Mean")]
    out = {lab: {} for _, lab in labels}
    for w in ws:
        if not (ylo <= w[1] <= yhi):
            continue
        v = num(w[4])
        if v is None:
            continue
        xc = (w[0] + w[2]) / 2
        cbest = min(cols, key=lambda c: abs(cols[c] - xc))
        if abs(cols[cbest] - xc) > 12:
            continue
        ybest = min(labels, key=lambda l: abs(l[0] - w[1]))
        if abs(ybest[0] - w[1]) > 3:
            continue
        out[ybest[1]][cbest] = v
    return out

def check_means(rows, colnames, tol=F(5, 10000), inject=None):
    ok = True
    for c in colnames:
        vals = [rows[g][c] for g in rows if g != "Mean"]
        if inject == c:
            vals[0] += F(1, 10)
        m = sum(vals) / len(vals)
        pr = rows["Mean"].get(c)
        good = pr is not None and abs(m - pr) <= tol
        ok &= good
        print(f"  {c:>12}: n={len(vals)} sum={float(sum(vals)):+.3f} mean={float(m):+.5f} printed={float(pr) if pr is not None else None} {'OK' if good else 'MISMATCH'}")
    return ok

# Table 2 (journal p. 651 = PDF p. 7); table lies in the left column below Fig. 3
p7 = doc[6]
ws = p7.get_text("words")
print("[2] Table 2 (PDF p7)")
idw = [w for w in ws if w[4] == "ID" and w[0] < 100][0]  # header row "RGI ID  RMSD [m] MAPD  RMSD [m] MAPD"
hy = [w for w in ws if w[4] in ("[m]", "MAPD") and abs(w[1] - idw[1]) < 1]
hy.sort(key=lambda w: w[0])
centres = [(w[0] + w[2]) / 2 for w in hy]
print("  header words:", [(w[4], round(w[0], 1), round(w[1], 1)) for w in hy])
names = ["RMSD_in", "MAPD_in", "RMSD_logo", "MAPD_logo"]
cols2 = dict(zip(names, centres))
y0 = hy[0][1]
r2 = table_rows(p7, y0 + 5, y0 + 100, cols2)
for g in r2:
    print("   ", g, {k: float(v) for k, v in r2[g].items()})
print("  printed-mean check (MAPD tol 0.005; RMSD tol 1 m because entries are rounded integers)")
check_means(r2, ["MAPD_in", "MAPD_logo"], tol=F(5, 1000))
check_means(r2, ["RMSD_in", "RMSD_logo"], tol=F(1, 1))
print("  negative control (inject +0.10 in first LOGO MAPD):")
nc = check_means(r2, ["MAPD_logo"], tol=F(5, 1000), inject="MAPD_logo")
print("  negative control detected:", not nc)
lm = sum(r2[g]["MAPD_logo"] for g in r2 if g != "Mean") / 7
print(f"  LOGO mean MAPD as fraction = {float(lm):.4f} -> {float(lm)*100:.1f} %; text says '0.58 %' = {0.0058:.4f}")

# Table E2 (journal p. 658 = PDF p. 14)
print("[3] Tables E1/E2 (PDF p14)")
p14 = doc[13]
ws = p14.get_text("words")
hdr = {w[4]: (w[0]+w[2])/2 for w in ws if w[4] == "RMSDrel"}
xs = sorted((w[0]+w[2])/2 for w in ws if w[4] == "RMSDrel" and w[1] > 250)
colsE = dict(zip(["MassCons", "Velocity", "Smooth", "NegThick"], xs))
print("  header x-centres:", [round(x, 1) for x in xs])
rE2 = table_rows(p14, 285, 380, colsE)
for g in rE2:
    print("   ", g, {k: float(v) for k, v in rE2[g].items()})
okE2 = check_means(rE2, list(colsE))
print("  E2 all printed means reproduced:", okE2)
print("  negative control (inject +0.10 into first Velocity entry):")
print("  negative control detected:", not check_means(rE2, ["Velocity"], inject="Velocity"))
xs1 = sorted((w[0]+w[2])/2 for w in ws if w[4] == "RMSDrel" and w[1] < 110)
rE1 = table_rows(p14, 110, 205, dict(zip(["MassCons", "Velocity", "Smooth", "NegThick"], xs1)))
for g in rE1:
    print("   ", g, {k: float(v) for k, v in rE1[g].items()})
okE1 = check_means(rE1, ["MassCons", "Velocity", "Smooth", "NegThick"], tol=F(1, 1000))
print("  E1 printed means reproduced (tol 0.001):", okE1)

pm = [abs(rE1["Mean"][c]) for c in colsE] + [abs(rE2["Mean"][c]) for c in colsE]
print("  reading A, per-column |mean| (E1 then E2):", [float(x) for x in pm])
print("  reading A: columns with |mean| >= 0.05:", [c for c in colsE if abs(rE2['Mean'][c]) >= F(5, 100)])
allE2 = [abs(rE2[g][c]) for g in rE2 if g != "Mean" for c in colsE]
allE1 = [abs(rE1[g][c]) for g in rE1 if g != "Mean" for c in rE1[g]]
print(f"  reading B, mean |RMSDrel| over all E2 cells: {float(sum(allE2)/len(allE2)):.4f} (n={len(allE2)})")
print(f"  reading B, mean |RMSDrel| over all E1+E2 cells: {float((sum(allE1)+sum(allE2))/(len(allE1)+len(allE2))):.4f}")
print(f"  reading C, mean of the four E2 column means: {float(sum(rE2['Mean'][c] for c in colsE)/4):+.4f}")
