"""Split a TEI file at <pb/> markers and print page numbers plus text of selected pages.
Usage: python -I pages.py FILE.xml [list | show N [N ...] | grep REGEX]
"""
import re
import sys

src = open(sys.argv[1], encoding="utf-8").read()
body = src[src.find("<text"):]
parts = re.split(r"(<pb\b[^>]*>)", body)
pages = []  # (label, text)
label = "(before first pb)"
buf = []
for p in parts:
    if p.startswith("<pb"):
        pages.append((label, "".join(buf)))
        m = re.search(r'\bn="([^"]*)"', p)
        label = m.group(1) if m else p
        buf = []
    else:
        buf.append(p)
pages.append((label, "".join(buf)))


def plain(t):
    t = re.sub(r"<[^>]+>", " ", t)
    return re.sub(r"\s+", " ", t).strip()


cmd = sys.argv[2]
if cmd == "list":
    print(len(pages), "segments")
    print(" ".join(l for l, _ in pages))
elif cmd == "show":
    want = set(sys.argv[3:])
    for l, t in pages:
        if l in want:
            print("=== page", l)
            print(plain(t))
elif cmd == "grep":
    rx = re.compile(sys.argv[3])
    for l, t in pages:
        for m in rx.finditer(plain(t)):
            s = plain(t)
            print(l, "|", s[max(0, m.start() - 80): m.end() + 80])
