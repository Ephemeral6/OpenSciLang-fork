"""Restore the immutable input data and the exact reviewed first-stage programs.
Review every executable and the source in packet.json before running. Digests are not a sandbox."""
from pathlib import Path
import json,hashlib,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import unpack

def get(p):return json.loads(Path(p).read_bytes())

def main(archive):
    first=get("initial-lock.json")["sha256"]
    later=get("later-lock.json")
    assert get("reviewed.json")==later["first"]
    for name in ("primary-dev.json","secondary-dev.json","build.py"):
        p=Path(name)
        if not p.exists():
            b=(archive/name).read_bytes()
            assert hashlib.sha256(b).hexdigest()==first[name]
            with p.open("xb") as f:f.write(b)
    for group in (first,later["sha256"]):
        for name,h in group.items():
            assert Path(name).name==name
            if Path(name).exists():assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h
    unpack.unpack()
    import expansion
    expansion.initial(0)

if __name__=="__main__":main(Path(sys.argv[1]) if len(sys.argv)>1 else Path("..","collective-answer-loss"))
