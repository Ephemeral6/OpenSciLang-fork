"""Independent text and XML checks of Rougier & Hunter, Appl. Sci. 2021, 11, 7371.

Inputs (download yourself):
  ed.pdf  https://www.mdpi.com/2076-3417/11/16/7371/pdf
  ed.xml  https://mdpi-res.com/d_attachment/applsci/applsci-11-07371/article_deploy/applsci-11-07371.xml
Usage: python -I check_editorial.py ed.pdf ed.xml   (needs pypdf)
"""
import math
import re
import sys

from pypdf import PdfReader

pages = [p.extract_text() or "" for p in PdfReader(sys.argv[1]).pages]
full = "\n".join(pages)
flat = re.sub(r"\s+", " ", full)
print("pdf pages:", len(pages))

# stress-like Greek symbols, with context
for ch, name in [("σ", "sigma"), ("τ", "tau"), ("ε", "epsilon"), ("Δ", "Delta")]:
    hits = [m.start() for m in re.finditer(ch, flat)]
    print(f"{name}: {len(hits)}")
    for h in hits:
        print("   ...", flat[max(0, h - 50):h + 30], "...")

print("'=' count:", full.count("="))
print("numbered-equation lines '(n)' at line end:", len(re.findall(r"\(\d+\)\s*$", full, re.M)))
print("dimensioned numbers:", re.findall(r"\b\d+(?:\.\d+)?\s*(?:mm|MPa|GPa|kN|N\b|m\b)", flat))
terms = ["crack length", "specimen width", "a/W", "stress intensity", "fracture toughness",
         "J-integral", "energy release", "Equation", "Eq.", "Table", "Figure", "width", "length"]
for i, t in enumerate(pages, 1):
    f = re.sub(r"\s+", " ", t)
    print(f"p{i} keyword hits:", {k: f.count(k) for k in terms if f.count(k)})
for m in re.finditer("length", flat):
    print("   length context:", flat[max(0, m.start() - 30):m.start() + 20])

# publisher JATS XML element counts
s = open(sys.argv[2], encoding="utf-8").read()
for tag in ["disp-formula", "inline-formula", "table-wrap", "fig", "mml:math"]:
    print(f"xml <{tag}>:", len(re.findall(r"<%s[\s>]" % re.escape(tag), s)))
for m in re.finditer(r"<inline-formula.*?</inline-formula>", s, re.S):
    txt = re.sub(r"<[^>]+>", "", m.group(0))
    txt = re.sub(r"&#x([0-9A-Fa-f]+);", lambda g: chr(int(g.group(1), 16)), txt)
    print("   inline formula:", re.sub(r"\s+", "", txt))

# hand example using Li et al. 2020 (editorial ref. [11]) Eq. (1): sigma_t = 2P/(pi D t) = 0.636 P/(D t)
P, D, t = 1250.0, 50.0, 25.0  # N, mm, mm (P is a synthetic test load)
exact = 2 * P / (math.pi * D * t)
approx = 0.636 * P / (D * t)
print(f"Eq.(1) exact {exact:.10f} MPa, 0.636-coefficient {approx:.10f} MPa, diff {exact - approx:.8f} MPa")
print("D,t doubled, P fixed ratio:", 2 * P / (math.pi * 2 * D * 2 * t) / exact,
      "; P x4 ratio:", 2 * 4 * P / (math.pi * 2 * D * 2 * t) / exact)
