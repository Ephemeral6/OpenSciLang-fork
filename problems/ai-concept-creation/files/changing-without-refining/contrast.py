"""Check which output changed on the measured table and on fresh rows."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
for f,h in json.loads(Path("reviewed.json").read_bytes()).items():
    assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
import L46_model1 as first
import L46_model2 as second

def data(t):
    return np.loadtxt("panels/"+t+".csv",delimiter=",",skiprows=1)
def mean_square(d):
    return float(np.mean(np.square(d)))
def center(x):
    return x-x.mean(axis=1,keepdims=True)
def run(n):
    train=np.vstack((data("train"),data("v1")))[:n]
    assert len(train)==n
    tests={s:data(s) for s in ("train","v1","v2","B")}
    models=[m.build(train[:,:4],train[:,4:])[0] for m in (first,second)]
    out={}
    for name,rows in tests.items():
        a,b=[np.array([f(row[:4]) for row in rows]) for f in models]
        gap=(b-a).mean(axis=1)
        result=dict(curves=len(rows),levels=gap.tolist(),max_centered=float(np.max(np.abs(center(b)-center(a)))),
                    changed=int(np.count_nonzero(abs(gap)>1.e-8)),rms=float(mean_square(b-a)**.5))
        if name!="B":
            y=rows[:,4:]
            result.update(mse=[mean_square(p-y) for p in (a,b)],shape=[mean_square(center(p)-center(y)) for p in (a,b)])
        out[name]=result
        print(n,name,{k:v for k,v in result.items() if k!="levels"})
    return out
if __name__=="__main__":
    report={str(n):run(n) for n in (43,49)}
    p=Path("contrast.json")
    content=(json.dumps(report,allow_nan=False,indent=1)+"\n").encode("ascii")
    if not p.exists():
        with p.open("xb") as f:f.write(content)
    assert p.read_bytes()==content
