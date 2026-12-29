"""Recover only the seven reviewed measuring instruments and the training rows."""
from pathlib import Path
import hashlib,sys,json
def sha(b):return hashlib.sha256(b).hexdigest()
def names():return ["known1.py"]+["X"+str(j)+"_w2.py" for j in range(1,7)]+["train.csv","v1.csv"]
def take(src,p):
    if (src/p).exists():
        data=(src/p).read_bytes()
        if p.endswith(".csv"):data=data.replace(b"\r\n",b"\n").replace(b"\n",b"\r\n")
        return data
    items=json.loads((src/"packet.json").read_bytes())
    return items["files"][p].encode("utf8")
def get(src,first=False):
    lock=Path("instruments.json")
    if first:
        assert not lock.exists()
        mapping={name:sha(take(src,name)) for name in names()}
        with lock.open("x",encoding="utf8",newline="\n") as f:
            json.dump(mapping,f,indent=1)
            f.write("\n")
    mapping=json.loads(lock.read_bytes())
    for name in names():
        b=take(src,name)
        assert sha(b)==mapping[name],name
        dst=Path(name)
        if not dst.exists():
            with dst.open("xb") as f:f.write(b)
        assert sha(dst.read_bytes())==mapping[name]
    print("Seven instruments and two tables verified")
if __name__=="__main__":
    get(Path(sys.argv[1]),sys.argv[2:]==["initial"])
