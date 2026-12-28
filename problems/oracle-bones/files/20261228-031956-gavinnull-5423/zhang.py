"""Render selected printed pages of Zhang 2022 and search extracted text. Usage: python -I zhang.py paper.pdf outdir"""
import sys, re, pymupdf
doc = pymupdf.open(sys.argv[1])
FIRST = 167  # printed page number of PDF page 1
for pp in [171, 172, 173, 176, 178, 179, 180, 181, 182, 194]:
    pix = doc[pp - FIRST].get_pixmap(dpi=130)
    pix.save(f"{sys.argv[2]}/p{pp}.png")
for term in ["帚", "婦", "戎于", "不戎", "不其戎", "弗戎", "勿戎", "7007", "7760", "9027", "39942", "7000", "7001", "7003", "7006", "1049"]:
    hits = []
    for i, page in enumerate(doc):
        t = page.get_text().replace("\n", "")
        for m in re.finditer(re.escape(term), t):
            hits.append(f"p{i + FIRST}:{t[max(0, m.start() - 18):m.end() + 14]}")
    print(f"## {term}: {len(hits)}")
    for h in hits:
        print("  ", h)
