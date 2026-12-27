"""Sum OECD ENV/WKP(2007)1 Appendix 3 (all 136 port cities) and the Top-20 tables.

Usage: python -I sum_oecd.py 011766488208.pdf
Source: Nicholls et al. 2008, OECD Environment Working Paper No. 1,
https://doi.org/10.1787/011766488208 (PDF pages 54-58 = Appendix 3; 30 = Table 3; 32 = Table 5).
"""
import re
import sys

import pymupdf

NUM = re.compile(r"^-?[\d,]+(\.\d+)?$")


def num(s):
    return float(s.replace(",", ""))


doc = pymupdf.open(sys.argv[1])

# ---- Appendix 3: rows end with 10 numbers:
# pop2005, wind, popC, rankPopC, assetsC, rankAssetsC, popFAC, rankPopFAC, assetsFAC, rankAssetsFAC
rows = []
for pno in range(53, doc.page_count):
    text = doc[pno].get_text()
    if pno > 53 and "APPENDIX" not in text and not rows:
        continue
    toks = [t.strip() for t in text.splitlines() if t.strip()]
    if pno > 53 and not any(NUM.match(t) for t in toks[5:40]):
        break
    name = []
    i = 0
    while i < len(toks):
        run = toks[i:i + 10]
        if len(run) == 10 and all(NUM.match(t) for t in run) and name:
            v = [num(t) for t in run]
            rows.append((" ".join(name[-3:]), v))
            name = []
            i += 10
        else:
            if not NUM.match(toks[i]):
                name.append(toks[i])
            else:
                name = []  # stray number (page number etc.)
            i += 1

print("cities parsed:", len(rows))
popC = sum(r[1][2] for r in rows); assC = sum(r[1][4] for r in rows)
popF = sum(r[1][6] for r in rows); assF = sum(r[1][8] for r in rows)
print(f"All cities, scenario C  : pop {popC/1000:.2f} million, assets US${assC:.1f} bn")
print(f"All cities, scenario FAC: pop {popF/1000:.2f} million, assets US${assF:.1f} bn")
top_pop = [r for r in rows if r[1][7] <= 20]
top_ass = [r for r in rows if r[1][9] <= 20]
tp = sum(r[1][6] for r in top_pop); ta = sum(r[1][8] for r in top_ass)
print(f"Appendix FAC pop-rank<=20 : n={len(top_pop)}, pop {tp/1000:.2f} million ({100*tp/popF:.1f}% of total)")
print(f"Appendix FAC asset-rank<=20: n={len(top_ass)}, assets US${ta:.1f} bn ({100*ta/assF:.1f}% of total)")
both_pop_of_assettop = sum(r[1][6] for r in top_ass)
both_ass_of_poptop = sum(r[1][8] for r in top_pop)
print(f"  assets of the 20 pop-ranked cities: US${both_ass_of_poptop:.1f} bn; pop of the 20 asset-ranked cities: {both_pop_of_assettop/1000:.2f} million")
ranks = sorted(r[1][7] for r in rows)
print("pop ranks complete 1..N:", ranks == list(range(1, len(rows) + 1)))
ranks = sorted(r[1][9] for r in rows)
print("asset ranks complete 1..N:", ranks == list(range(1, len(rows) + 1)))


# ---- Tables 3 and 5: last two numbers in each row are FAC pop (000) and FAC assets (US$bn)
def table_rows(pno):
    toks = [t.strip() for t in doc[pno - 1].get_text().splitlines() if t.strip()]
    out = []
    i = 0
    while i < len(toks):
        run = toks[i:i + 8]
        if len(run) == 8 and all(NUM.match(t) for t in run):
            out.append([num(t) for t in run])
            i += 8
        else:
            i += 1
    return out


t3 = table_rows(30); t5 = table_rows(32)
print(f"Table 3 rows={len(t3)}: sum FAC pop = {sum(r[6] for r in t3)/1000:.2f} million")
print(f"Table 5 rows={len(t5)}: sum FAC assets = US${sum(r[7] for r in t5):.1f} bn")
