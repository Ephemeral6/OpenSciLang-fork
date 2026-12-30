"""Create or restore the promised CSV/Markdown records without evaluating any file."""
from pathlib import Path
import hashlib,json,sys
def root(t,s):return Path("locked",t,str(s))
def ordered():
    for t in [f"J{i}" for i in range(1,7)]:
        for s in range(1,4):
            r=root(t,s)
            names=["files.json","review"+str(s)+".md"]
            names+=["edits"+str(s)+".csv"] if s<3 else ["editsQ.csv","editsR.csv"]
            for n in names:yield f"{t}/{s}/{n}",r/n
def check():
    d=json.loads(Path("draw.json").read_bytes())
    total=0
    for t in d["receipt"]:
        for s in (1,2,3):
            r=root(t,s)
            j=json.loads((r/"files.json").read_bytes())
            if s<3:assert j==d["receipt"][t][str(s)]
            for n,h in j["hashes"].items():
                assert Path(n).name==n
                if h=="missing":
                    assert not (r/n).exists()
                else:
                    assert hashlib.sha256((r/n).read_bytes()).hexdigest()==h
                    total+=1
    print(total,"file digests checked")
def run(mode):
    p=Path("observations.json")
    if mode=="pack":
        a={k:f.read_bytes().decode("utf8") for k,f in ordered() if f.exists()}
        b=(json.dumps(a,ensure_ascii=False,indent=1)+"\n").encode("utf8")
        if not p.exists():
            with p.open("xb") as g:g.write(b)
        assert p.read_bytes()==b
    elif mode=="restore":
        a=json.loads(p.read_bytes())
        for k,f in ordered():
            if k not in a:continue
            b=a.pop(k).encode("utf8")
            f.parent.mkdir(exist_ok=True,parents=True)
            if not f.exists():
                with f.open("xb") as g:g.write(b)
            assert f.read_bytes()==b
        assert not a
    else:raise ValueError(mode)
    check()
if __name__=="__main__":run(sys.argv[1])
