"""Extract the sentences and Table 1 needed for the check from JATS full-text XML.

Usage: python -I extract.py PMC6197663.xml PMC6806575.xml PMC12752881.xml
Only the standard library is used; nothing is downloaded or executed.
"""
import re
import sys
import xml.etree.ElementTree as ET

KEYS = ["13.08", "5,411", "5411", "2,901", "8,312", "censored", "Riyadh", "708"]


def text(el):
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def sentences(root):
    out = []
    for p in root.iter():
        if p.tag in ("p", "title") and p.find(".//table") is None:
            for s in re.split(r"(?<=[.;])\s+(?=[A-Z])", text(p)):
                out.append(s)
    return out


def table1(root):
    for tw in root.iter("table-wrap"):
        lab = tw.find("label")
        if lab is not None and text(lab).rstrip(".") == "Table 1":
            print("TABLE1 caption:", text(tw.find("caption")) if tw.find("caption") is not None else "")
            for tr in tw.iter("tr"):
                print("ROW\t" + "\t".join(text(c) for c in tr if c.tag in ("td", "th")))


def refs(root, wanted):
    for ref in root.iter("ref"):
        rid = ref.get("id", "")
        lab = ref.find("label")
        lab = text(lab) if lab is not None else ""
        if lab in wanted or rid in wanted:
            print("REF", lab or rid, "|", text(ref)[:300])


for path in sys.argv[1:]:
    root = ET.parse(path).getroot()
    print("=" * 20, path)
    for s in sentences(root):
        if any(k in s for k in KEYS):
            print("SENT:", s)
    table1(root)
    refs(root, {"3", "4", "7"})
