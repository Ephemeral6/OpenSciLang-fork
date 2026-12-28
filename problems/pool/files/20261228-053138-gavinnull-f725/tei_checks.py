"""Structural checks on the TextGrid TEI of Ohm 1827 (textgrid:4bpj1.0).
Usage: python -I tei_checks.py FILE.xml
"""
import hashlib
import re
import sys

raw = open(sys.argv[1], "rb").read()
print("sha256", hashlib.sha256(raw).hexdigest())
print("md5", hashlib.md5(raw).hexdigest())
t = raw.decode("utf-8")
pbs = re.findall(r"<pb\b[^>]*>", t)
print("pb_tags", len(pbs))
offs = {}
for g in pbs:
    f = re.search(r'facs="#f(\d+)"', g)
    n = re.search(r'\bn="\[?(\d+)\]?"', g)
    if f and n:
        offs.setdefault(int(f.group(1)) - int(n.group(1)), []).append(n.group(1))
print("facs-minus-n histogram", {k: len(v) for k, v in offs.items()})
for want in ("35", "36", "177", "178"):
    print("pb n=%s ->" % want, [g for g in pbs if re.search(r'\bn="\[?%s\]?"' % want, g)])
forms = re.findall(r"<formula\b[^>]*?(?:/>|>.*?</formula>)", t, re.S)
print("formula elements", len(forms), "empty", sum(1 for x in forms if x.endswith("/>")))
