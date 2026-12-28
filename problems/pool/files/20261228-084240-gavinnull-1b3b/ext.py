import re, html, sys
s = open(sys.argv[1], encoding="utf8").read()
starts = [m.start() for m in re.finditer("<table", s)]
print("ntables", len(starts))
for k in starts:
    j = s.find("</table>", k)
    cap = s[max(0, k - 1500):k]
    cap = re.sub(r"<[^>]+>", " ", cap)
    print("CAPTION-CONTEXT:", html.unescape(" ".join(cap.split()))[-600:])
    t = s[k:j]
    t = re.sub(r"<sup>(.*?)</sup>", r"^\1", t, flags=re.S)
    t = re.sub(r"<sub>(.*?)</sub>", r"_\1", t, flags=re.S)
    t = re.sub(r"</t[dh]>", " | ", t)
    t = re.sub(r"</tr>", "\n", t)
    t = re.sub(r"<[^>]+>", "", t)
    t = html.unescape(t)
    t = "\n".join(" ".join(l.split()) for l in t.split("\n") if l.strip())
    print(t)
    print("=====")
