# Extract Table 3 of Kang, Kim & Kim (2017) from the PDF text layer by column x-position.
import sys, pymupdf, json
d = pymupdf.open(sys.argv[1])
cols = [("q",215,260),("dT",280,312),("dTe",315,340),("R",350,386),("Re",388,420),("Nu",425,458),("Nue",460,490)]
rows = []
for pno in (5, 6):
    ws = [w for w in d[pno].get_text("words") if w[4] != "\u00b1"]
    lines = {}
    for w in ws:
        lines.setdefault(round(w[1]), []).append(w)
    H = N = None
    for y in sorted(lines):
        L = lines[y]
        rec = {}
        for w in L:
            for name, a, b in cols:
                if a <= w[0] < b:
                    try: rec[name] = float(w[4])
                    except ValueError: pass
        if len(rec) == 7:
            rows.append(dict(page=pno+1, y=y, **rec))
    # attach H, N by nearest label row
    labels = [(round(w[1]), w[0], w[4]) for w in ws if w[0] < 200]
    for r in rows:
        if r["page"] != pno+1: continue
        hs = [l for l in labels if 100 < l[1] < 150]
        ns = [l for l in labels if 150 < l[1] < 200]
        # group = 5 rows; label sits at middle row
        r["_hs"] = hs; r["_ns"] = ns
out = []
for i, r in enumerate(rows):
    # each block of 5 consecutive rows; label at row 3 of block
    blk = i // 5
    mid = rows[blk*5+2]
    hs = min(r["_hs"], key=lambda l: abs(l[0]-mid["y"]))
    ns = min(r["_ns"], key=lambda l: abs(l[0]-mid["y"]))
    out.append([float(hs[2]), int(ns[2]), r["q"], r["dT"], r["dTe"], r["R"], r["Re"], r["Nu"], r["Nue"]])
print(len(out))
json.dump(out, open(sys.argv[2], "w"))
for i, o in enumerate(out, 1): print(i, o)
