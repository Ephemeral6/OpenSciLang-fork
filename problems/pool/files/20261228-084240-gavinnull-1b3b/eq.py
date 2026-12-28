import sys, re
from xml.etree import ElementTree as ET
root = ET.parse(sys.argv[1]).getroot()


def ser(e):
    tag = e.tag.split("}")[-1]
    kids = list(e)
    if not kids:
        return (e.text or "").strip()
    inner = [ser(k) for k in kids]
    if tag == "mfrac":
        return "(" + inner[0] + ")/(" + inner[1] + ")"
    if tag == "msup":
        return inner[0] + "^" + inner[1]
    if tag == "msub":
        return inner[0] + "_" + inner[1]
    if tag == "msqrt":
        return "sqrt(" + " ".join(inner) + ")"
    return " ".join(inner)


for df in root.iter():
    if df.tag.split("}")[-1] == "disp-formula" and df.get("id") in ("e1", "e2"):
        lab = [x for x in df.iter() if x.tag.split("}")[-1] == "label"]
        math = [x for x in df.iter() if x.tag.split("}")[-1] == "math"]
        print(df.get("id"), lab[0].text if lab else "", ser(math[0]) if math else ET.tostring(df)[:500])
