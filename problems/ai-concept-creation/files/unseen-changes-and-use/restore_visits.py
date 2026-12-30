"""Restore exact approved candidate bytes to a fresh replay folder. No code runs."""
import json,re,hashlib
from pathlib import Path
items=json.loads(Path("visits.json").read_bytes())
approved=items["approved"]
root=Path("snapshots","saved")
root.mkdir(exist_ok=True,parents=True)
text=Path("snapshots.txt").read_text(encoding="utf8").split("\n")
assert text.pop()==""
i=0
seen=set()
while i<len(text):
    assert text[i].startswith("##### ")
    r=json.loads(text[i][6:])
    h=r["sha256"]
    assert re.fullmatch("[a-f0-9]{64}",h) and h not in seen
    name=approved[h]
    assert re.fullmatch(r"L[34][1-6]-"+h+r"\.txt",name)
    n=r["n"]
    assert 0<=n<=len(text)-i-1
    crlf=set(r["crlf"])
    val="".join(line+("" if j==n-1 and not r["end"] else ("\r\n" if j in crlf else "\n")) for j,line in enumerate(text[i+1:i+n+1]))
    raw=val.encode("utf8")
    assert hashlib.sha256(raw).hexdigest()==h
    p=root/name
    if not p.exists():
        with p.open("xb") as g:g.write(raw)
    assert p.read_bytes()==raw
    seen.add(h)
    i+=n+1
assert set(approved)==seen
print(len(seen),"snapshots restored")
