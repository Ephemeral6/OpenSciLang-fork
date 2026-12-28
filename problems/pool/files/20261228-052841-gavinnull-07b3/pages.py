# Per-page OCR extraction from archive.org djvu.xml + page_numbers.json.
# Usage (inputs downloaded first, e.g. for the 1827 BSB copy):
#   curl -sL -O https://archive.org/download/10860421bsb/10860421bsb_djvu.xml
#   curl -sL -o 10860421bsb_pn.json https://archive.org/download/10860421bsb/10860421bsb_page_numbers.json
#   python -I pages.py 10860421bsb_djvu.xml 10860421bsb_pn.json de.txt
# Same for Scientific Memoirs vol. 2 (1841): item s1id11857360.
# Output: plain text with "===== leaf N printed P =====" markers (P = printed page number).
import sys, json, re
import xml.etree.ElementTree as ET
xmlf, pnf, outf = sys.argv[1:4]
pn = json.load(open(pnf))
pages = pn.get("pages", [])
leaf2pn = {p["leafNum"]: p.get("pageNumber","") for p in pages}
tree = ET.parse(xmlf)
out = open(outf, "w")
for i, obj in enumerate(tree.iter("OBJECT")):
    leaf = i + 1
    for prm in obj.iter("PARAM"):
        if prm.get("name") == "PAGE":
            m = re.search(r"_(\d+)\.djvu", prm.get("value",""))
            if m: leaf = int(m.group(1))
    out.write(f"\n===== leaf {leaf} printed {leaf2pn.get(leaf,'?')} =====\n")
    for line in obj.iter("LINE"):
        out.write(" ".join((w.text or "") for w in line.iter("WORD")) + "\n")