"""Rebuild a study directory from published archives without overwriting files.
Run in an isolated working copy. Inspect the programs in both packets before execution."""
from pathlib import Path
import json,hashlib,re,sys

def js(p):return json.loads(Path(p).read_bytes())
def sha(b):return hashlib.sha256(b).hexdigest()
def store(name,blob,expected):
    assert sha(blob)==expected and Path(name).name==name
    p=Path(name)
    if not p.exists():
        with p.open("xb") as f:f.write(blob)
    assert p.read_bytes()==blob,name

def main(archive,prior,*new):
    a=Path(archive)
    hashes=js(a/"input-digests.json")
    for name in ("trial.py","build.py","primary-dev.json","secondary-dev.json"):
        store(name,(Path(prior)/name).read_bytes(),hashes[name])
    checked={}
    for folder,regexp,number in [(a,r"Z[1-6]_(?:q|r|m[123])\.py",30)]+(
            [(Path(new[0]),r"X[1-6]_w[12]\.py",12)] if new else []):
        pkg=js(folder/"packet.json")
        listing=js(folder/"reviewed.json")
        keep=[k for k in pkg["files"] if re.fullmatch(regexp,k)]
        assert len(keep)==number,(folder,keep)
        for name in keep:
            h=pkg["sha256"][name]
            assert listing[name]==h
            store(name,pkg["files"][name].encode("utf-8"),h)
            checked[name]=h
    if new:
        for i,section in enumerate(("bridge","final")):
            source=Path(new[-1] if i else new[0])
            if not (source/("capture-"+section+".json")).exists():continue
            for side,info in js(source/("capture-"+section+".json"))["sources"].items():
                assert side in ("primary","secondary")
                fname=side+"-"+section+".json"
                store(fname,(source/fname).read_bytes(),info["digest"])
    p=Path("reviewed.json")
    old=js(p) if p.exists() else {}
    assert all(k in checked and checked[k]==v for k,v in old.items())
    p.write_text(json.dumps(checked,sort_keys=True,indent=1),encoding="ascii")
    print("Verified",len(checked),"forecast and measurement files")

if __name__=="__main__":main(*sys.argv[1:])
