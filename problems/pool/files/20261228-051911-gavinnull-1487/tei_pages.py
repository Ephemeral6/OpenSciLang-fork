"""Locate printed pages, section heads and numbered paragraphs in the TextGrid TEI of
Ohm, Die galvanische Kette (Berlin: Riemann, 1827), textgrid:4bpj1.0.

Download the TEI first (316458 bytes, md5 638b564e3e04559a33eae56027b148c2):
  curl -L -o tg.xml https://textgridlab.org/1.0/tgcrud-public/rest/textgrid:4bpj1.0/data
Usage:
  python -I tei_pages.py tg.xml
Formulas are empty <formula/> elements in this TEI; they are shown as [[FORMULA]] and must be read
from page images (DTA facsimile number = the facs attribute printed for each page)."""
import re
import sys

s = open(sys.argv[1], encoding="utf-8").read()
pbs = [(m.start(), m.end(), re.search(r'facs="([^"]*)"', m.group(0)), re.search(r'\bn="([^"]*)"', m.group(0)))
       for m in re.finditer(r"<pb\b[^>]*>", s)]
pbs = [(a, b, f.group(1) if f else "?", n.group(1) if n else "?") for a, b, f, n in pbs]
print("pb elements:", len(pbs), "| formula elements:", len(re.findall(r"<formula\b", s)),
      "| non-empty formulas:", len(re.findall(r"<formula\b[^>]*>[^<]+</formula>", s)))
print("DTA name mentioned in TEI:", sorted(set(re.findall(r"ohm_[a-z]+_1827", s))))


def page_at(pos):
    p = "?"
    for a, _, _, n in pbs:
        if a > pos:
            break
        p = n
    return p


for m in re.finditer(r"<head\b[^>]*>(.*?)</head>", s, flags=re.S):
    print("HEAD p.%s: %s" % (page_at(m.start()), " ".join(re.sub(r"<[^>]+>", " ", m.group(1)).split()[:8])))
for num in ("12", "18", "19", "24"):
    for m in re.finditer(r"(?:<p>|<lb/>)\s*(?:<hi[^>]*>)?\s*%s\)" % num, s):
        print("PARA %s) starts on p.%s" % (num, page_at(m.start())))


def clean(t):
    t = re.sub(r"<formula\b[^>]*/>|<formula\b[^>]*>.*?</formula>", "[[FORMULA]]", t, flags=re.S)
    t = re.sub(r"<lb\s*/>", " ", t)
    return " ".join(re.sub(r"<[^>]+>", "", t).split())


for k, (a, b, facs, n) in enumerate(pbs):
    if n in {"9", "10", "11", "34", "35", "36", "146", "147", "148", "177", "178"}:
        end = pbs[k + 1][0] if k + 1 < len(pbs) else len(s)
        print("\n=== p.%s (facs %s)\n%s" % (n, facs, clean(s[b:end])))
