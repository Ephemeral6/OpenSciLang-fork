"""Print font size and baseline of each span in the Conclusion 2 formula of
Hu et al. (2022) PDF, to tell a nested exponent from a product.
Usage: python -I check_pdf.py paper.pdf  (requires PyMuPDF)."""
import sys
import fitz

d = fitz.open(sys.argv[1])
print("pages", d.page_count)
for pno in range(d.page_count):
    p = d[pno]
    for b in p.get_text("dict")["blocks"]:
        for ln in b.get("lines", []):
            s = "".join(sp["text"] for sp in ln["spans"])
            if "24.237" in s or "0.0463" in s:
                print("== page", pno + 1)
                for sp in ln["spans"]:
                    print("  baseline_y=%.2f size=%.2f %r" % (sp["origin"][1], sp["size"], sp["text"]))
