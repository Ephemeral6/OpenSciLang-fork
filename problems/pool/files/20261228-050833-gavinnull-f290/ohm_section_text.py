"""Print the plain text of numbered sections of Ohm 1827 (TextGrid TEI) with page markers.
Usage: python -I extract.py ohm.xml FIRST_SECTION [LAST_SECTION]"""
import re, sys

s = open(sys.argv[1], encoding="utf-8").read()
a = int(sys.argv[2]); b = int(sys.argv[3]) if len(sys.argv) > 3 else a
i = s.find("<p>%d) " % a)
j = s.find("<p>%d) " % (b + 1), i + 1)
t = s[i:j if j > 0 else len(s)]
t = re.sub(r'<pb[^>]*n="(\d+)"[^>]*/>', r' [p.\1] ', t)
t = t.replace("<lb/>", "\n")
t = re.sub(r"<[^>]+>", "", t)
print("chars", i, j)
print(t)
