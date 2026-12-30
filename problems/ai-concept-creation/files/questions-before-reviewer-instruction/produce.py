"""Provide anonymous numerical records to the independent reviewers.
Execute only after reading and checking the predictor sources in the study.
"""
from pathlib import Path
import sys,hashlib,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E

NAMES={"P":("L21",1),"Q":("L21",3),"R":("L46",1)}
def save(name,obj):
    p=Path(name)
    b=(json.dumps(obj,indent=1,ensure_ascii=False,allow_nan=False)+"\n").encode("utf8")
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b
def send(out,**arrays):
    p=Path(out)
    if not p.exists():
        with p.open("xb") as f:np.savez_compressed(f,**arrays)
    stats={}
    with np.load(p,allow_pickle=False) as d:
        assert set(d.files)==set(arrays)
        for name,a in arrays.items():
            assert np.array_equal(a,d[name])
            stats[name]=dict(shape=list(a.shape),sha=hashlib.sha256(a.astype("<f8").tobytes(order="C")).hexdigest())
    return stats
def world(k):
    person,stage=NAMES[k]
    a=E.training(stage)
    x,y=a[:,:4].copy(),a[:,4:].copy()
    programs=[E.get_code(person+"_model"+str(t)+".py")["build"] for t in (1,2)]
    def test(y,q):
        return np.stack([E.responses(fn(x.copy(),y.copy())[0],q) for fn in programs])
    return x,y,test
def public(k):
    x,y,judge=world(k)
    base=judge(y,x)
    forward=np.empty((2,y.size,*y.shape))
    back=np.empty_like(forward)
    for j in range(y.size):
        v=np.zeros_like(y)
        v.flat[j]=.0001
        forward[:,j]=judge(y+v,x)
        back[:,j]=judge(y-v,x)
    meta=send(k+".npz",x=x,y=y,base=base,plus=forward,minus=back)
    save("batch-"+k+".json",meta)
    print(k,len(x),Path(k+".npz").stat().st_size,flush=True)
if __name__=="__main__":
    for name in sys.argv[1:]:public(name)
