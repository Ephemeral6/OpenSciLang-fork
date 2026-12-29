"""Extract exact reviewed source and optional numerical submissions. Does not run them.
Inspect all files yourself before executing the evaluation. A digest is not a safety check."""
from pathlib import Path
import hashlib,json,re

def unpack():
    packet=json.loads(Path("packet.json").read_bytes())
    manifest=json.loads(Path("reviewed.json").read_bytes())
    assert set(packet["files"])==set(packet["sha256"])
    assert {n:h for n,h in packet["sha256"].items() if n.endswith(".py")}==manifest
    for name,s in packet["files"].items():
        assert re.fullmatch(r"X[1-6]_(?:m[1-4]|w[12])\.py",name),name
        data=s.encode("utf8")
        assert hashlib.sha256(data).hexdigest()==packet["sha256"][name]
        p=Path(name)
        if not p.exists():
            with p.open("xb") as f:f.write(data)
        assert p.read_bytes()==data,name
    print("Extracted and checked",len(packet["files"]),"files")

if __name__=="__main__":unpack()
