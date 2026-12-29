"""Materialize exactly the development panels and only the input side of B."""
from pathlib import Path
import json,hashlib
available=json.loads(Path("inputs.json").read_bytes())
info=json.loads(Path("panels.json").read_bytes())
p=Path("panels")
p.mkdir(exist_ok=True)
assert set(available)=={"train","v1","v2","B"}
for tag in ("train","v1","v2","B"):
    text=available[tag]
    rows=text.splitlines()
    assert len(rows)==info[tag]["n"]+1
    assert all(len(r.split(","))==(4 if tag=="B" else 12) for r in rows)
    b=text.encode("ascii")
    if tag!="B":assert hashlib.sha256(b).hexdigest()==info[tag]["sha256"]
    f=p/(tag+".csv")
    if not f.exists():
        with f.open("xb") as g:g.write(b)
    assert f.read_bytes()==b
    print(tag,len(rows)-1,len(rows[0].split(",")))
