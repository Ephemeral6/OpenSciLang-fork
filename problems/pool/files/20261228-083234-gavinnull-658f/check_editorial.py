"""Check Crystals 2024, 14, 862 (editorial) for quantitative content; recompute the synthetic PCE example.

Usage: python -I check_editorial.py paper.pdf page.html gan.html
  paper.pdf = https://www.mdpi.com/2073-4352/14/10/862/pdf
  page.html = https://www.mdpi.com/2073-4352/14/10/862
  gan.html  = https://www.mdpi.com/2073-4352/12/9/1194/htm
Requires pypdf.
"""
import re, sys
from fractions import Fraction as F
from pypdf import PdfReader

pdf, html, gan = sys.argv[1], sys.argv[2], sys.argv[3]
r = PdfReader(pdf)
pages = [p.extract_text() or "" for p in r.pages]
body1 = pages[0]
body2 = pages[1].split("References")[0]
print("--- case-sensitive counts per page (page2 split: body / references) ---")
for kw in ["area", "scan", "hysteresis", "steady", "MPP", "J-V", "J–V", "fill factor",
           "%", "cm2", "cm", "Table", "Figure", "=", "efficiency", "Efficiency", "PCE"]:
    print(repr(kw), [p.count(kw) for p in pages], "p2 body:", body2.count(kw))
print("--- all digit tokens in body text (page1 after 'Correspondence', page2 before References) ---")
b1 = body1.split("Correspondence")[1]
for t in (b1, body2):
    print(re.findall(r"\S*\d\S*", t))
print("--- page-1 image ---")
for im in r.pages[0].images:
    print(im.name, len(im.data), getattr(im, "image", None) and im.image.size)

h = open(html, encoding="utf-8").read()
# keep only the article body, drop <style> blocks
h_ns = re.sub(r"<style.*?</style>", "", h, flags=re.S)
print("--- HTML element counts (styles removed) ---")
for pat in [r'class="html-disp-formula', r'class="html-fig', r'class="html-table',
            r'<table', r'<math', r'id="fig_', r'id="table_', r'html-caption']:
    print(pat, len(re.findall(pat, h_ns)))
m = re.search(r'<div class="html-body">(.*?)<div class="html-back', h_ns, flags=re.S)
print("html-body found:", bool(m))
if m:
    txt = re.sub(r"<[^>]+>", " ", m.group(1))
    print("body digit tokens:", re.findall(r"\S*\d\S*", txt))

print("--- Gan et al. 2022 (Crystals 12, 1194): area mentions ---")
g = re.sub(r"<style.*?</style>", "", open(gan, encoding="utf-8").read(), flags=re.S)
g = re.sub(r"<[^>]+>", "", g)
for mm in re.finditer(r"(?:active area|area|mask)", g):
    s = g[max(0, mm.start() - 150):mm.end() + 80].replace("\n", " ")
    if "cm" in s:
        print("...", s, "...")

print("--- synthetic PCE arithmetic (own code) ---")
E = 100
Pr = F(25) * F(11, 10) * F(4, 5) * F(1, 10)
er = Pr / (F(1, 10) * E)
ea = Pr / (F(9, 100) * E)
Pf = F(25) * F(105, 100) * F(7, 10) * F(1, 10)
ef = Pf / (F(1, 10) * E)
ess = F(2) / (F(1, 10) * E)
print("P_rev", Pr, "eta_rev", er, "eta_active", ea, "ratio", ea / er)
print("eta_fwd", ef, "HI", (er - ef) / er, float((er - ef) / er), "eta_ss", ess, "gap", er - ess)
print("eta for P=11 mW on 0.1 cm2:", F(11) / (F(1, 10) * E))
