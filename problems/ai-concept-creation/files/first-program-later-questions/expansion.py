"""Data interfaces and cumulative evaluators. Verify sources before running."""
from pathlib import Path
import sys,json,hashlib,textwrap,inspect
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import base
from build import build,starts,stamp

TAGS=tuple("X"+str(j) for j in range(1,7))
PANELS={1:(7200,7920),2:(7920,8640),3:(8640,10065),"D2":(10140,10320),"U2":(10440,10620)}
def hashbytes(b):
    return hashlib.sha256(b).hexdigest()

def code(name):
    assert name.startswith("X") and name.endswith(".py")
    raw=Path(name).read_bytes()
    checked=json.loads(Path("reviewed.json").read_bytes())
    assert checked[name]==hashbytes(raw)
    return raw.decode("utf-8-sig")

def methods(name):
    content=code(name)
    ns={}
    exec(compile(content,name,"exec",dont_inherit=True),ns)
    return ns

def init(history=False):
    x=build()
    for name,(lo,hi) in zip(("train","v1","v2","v3"),((0,7200),PANELS[1],PANELS[2],PANELS[3])):
        if name=="v3" and not history:break
        p=Path(name+".csv")
        if not p.exists():
            np.savetxt(p,x[lo:hi],delimiter=",",header="He19,Hp19,Hn19,He18,Hp18,Hn18,good19,good18",comments="",fmt="%.17g")
        assert np.array_equal(np.loadtxt(p,delimiter=",",skiprows=1),x[lo:hi])
    return x[:7200]

def source(rank,x,missing=()):
    assert rank in (0,1)
    part="# Read each function before running. This file contains only measurement definitions.\nimport numpy as np\n"
    part+=inspect.getsource(base.previous)+"\n"
    if rank:
        part+=inspect.getsource(base.extended)+"\n"
        extra=[]
        for name in TAGS:
            if name in missing:continue
            src=code(name+"_w1.py")
            part+="def instrument_"+name+"(values):\n"+textwrap.indent(src.strip(),"    ")+"\n    return float(measure(values))\n\n"
            extra.append("instrument_"+name+"(values)")
        parts="previous(values),extended(values),np.array(["+",".join(extra)+"])"
        part+="def raw(values):\n    return np.concatenate(("+parts+"))\n"
    else:
        part+="def raw(values):\n    return previous(values)\n"
    ns={}
    exec(compile(part,"bank","exec",dont_inherit=True),ns)
    blocks=starts(x,0,7200)
    values=np.array([ns["raw"](x[i:i+15,:6].copy()) for i in blocks])
    assert np.isfinite(values).all() and min(values.std(0))>1.e-6
    part+="\n_MEAN=np.array("+repr(values.mean(0).tolist())+")\n"
    part+="_STD=np.array("+repr(values.std(0).tolist())+")\n"
    part+="\ndef observe(b):\n    return (raw(b)-_MEAN)/_STD\n"
    return part

def initial(rank,missing=()):
    x=init(bool(rank))
    p=Path(f"known{rank}.py")
    text=source(rank,x,missing)
    if not p.exists():
        with p.open("x",encoding="utf8",newline="\n") as f:f.write(text)
    assert p.read_text(encoding="utf8")==text
    print(p,hashbytes(p.read_bytes()))

def public_bank(rank):
    assert rank in (0,1)
    name=f"known{rank}.py"
    b=Path(name).read_bytes()
    if Path("banks.json").exists():
        known=json.loads(Path("banks.json").read_bytes())
        if name in known:assert hashbytes(b)==known[name]
    ns={}
    exec(compile(b,name,"exec",dont_inherit=True),ns)
    return ns["observe"]

def instrument(tag,j,x):
    m=methods(f"{tag}_w{j}.py")["measure"]
    y=np.array([m(x[i:i+15,:6].copy()) for i in starts(x,0,7200)],dtype=float)
    assert y.shape==(465,) and np.isfinite(y).all()
    mean,sd=float(y.mean()),float(y.std())
    if sd<=1.e-6:raise ValueError("Measurement with insufficient variation")
    return m,mean,sd

def blind_bank(tag,x,missing=()):
    known=public_bank(1)
    functions=[instrument(t,2,x) for t in TAGS if t!=tag and t not in missing]
    def observe(b):
        return np.r_[known(b),[(f(b)-mean)/sd for f,mean,sd in functions]]
    return observe

if __name__=="__main__":
    initial(int(sys.argv[1]),sys.argv[2:])
