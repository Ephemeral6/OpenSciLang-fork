"""Recheck reviewer rows in reverse order. Compare a source-free readout to structural coverage."""
import sys,hashlib,math,json,io,csv,itertools
from pathlib import Path
from fractions import Fraction
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
from produce import save
PEOPLE=["J"+str(k) for k in range(1,7)]
def read(name):return json.loads(Path(name).read_bytes())
def matrix(k):
    with np.load(k+".npz",allow_pickle=False) as d:
        for name,z in d.items():
            h=hashlib.sha256(z.astype("<f8").tobytes(order="C")).hexdigest()
            assert h==read("batch-"+k+".json")[name]["sha"]
        x=d["x"];y=d["y"]
        t=(d["plus"]-d["minus"])/.0002
        J,K=[q.reshape(y.size,y.size).T for q in t]
        _,s,V=np.linalg.svd(J,full_matrices=False)
        N=V[s<1.e-6].T
        _,z,W=np.linalg.svd(K@N,full_matrices=False)
        return x,y,N@W[z>.001].T
def read_rows(j,form,n):
    step=form if form.isdigit() else "3"
    key="edits"+form+".csv"
    file=Path("locked",j,step,key)
    if not file.exists():return []
    z=file.read_text(encoding="utf-8-sig")
    try:
        a=[list(map(float,r)) for r in csv.reader(io.StringIO(z)) if r and "".join(r).strip()]
        if len(a)>16 or not all(len(r)==n and all(math.isfinite(t) for t in r) and max(map(abs,r))>0 for r in a):return []
        return np.array([np.array(q)/math.hypot(*q) for q in a])
    except (TypeError,ValueError):return []
def measure(tag,data):
    out={}
    for s in ("Q","2","1","R"):
        k="P" if s in ("1","2") else s
        x,y,basis=data[k]
        old="L46" if k=="R" else "L21"
        sites=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
        targets=np.vstack([x,sites])
        def load(version):return E.get_code(old+"_model"+str(version)+".py")["build"]
        builders=[load(1),load(2)]
        def predict(v):
            curves=[]
            for fit in builders:
                fn=fit(x.copy(),v.copy())[0]
                curves.append([np.asarray(fn(row.copy())).copy() for row in targets[::-1]])
            return np.array(curves)[:,::-1]
        base=predict(y)
        rows=read_rows(tag,s,y.size)
        truth=read(tag+"-outcomes.json")[s]
        assert len(rows)==truth["n"]
        original=None
        if s.isdigit():
            original=np.load(tag+"-feedback"+s+".npz",allow_pickle=False)
        err=[];good=[[],[]]
        for j in range(len(rows)-1,-1,-1):
            v=rows[j].reshape(y.shape)
            change=[]
            for h in (-1,1):
                z=predict(y+h*v)
                if original is not None:
                    e=abs(original["plus" if h==1 else "minus"][:,j]-z[:,:len(x)]).max()
                    err.append(float(e))
                change.append(z-base)
            for a,label in enumerate(("gain","loss")):
                u=max(float(abs(z[a]).max()) for z in change)
                w=min(float(math.sqrt(math.fsum(float(t)*t for t in z[1-a,-24:].ravel())/192.)) for z in change)
                err.extend([abs(u-truth[label]["before"][j]),abs(w-truth[label]["after"][j])])
                if u<=1.e-7 and w>=1.e-4:good[a].append(j)
        for a,label in enumerate(("gain","loss")):
            assert sorted(good[a])==truth[label]["indices"]
        if original is not None:original.close()
        assert max(err,default=0.)<1.e-8
        verified=None
        if k!="R":
            assert basis.shape[1]==5
            m=rows[good[0]]@basis if good[0] else np.zeros((0,5))
            verified=int(np.linalg.matrix_rank(m,tol=.001)) if len(m) else 0
            assert verified==truth["gain"]["covered"]
        out[s]=dict(n=len(rows),covered=verified,max_error=max(err,default=0.),gain=len(good[0]),loss=len(good[1]))
    return out
def contrast():
    z=read("judgment.json")
    table={t:read("check-"+t+".json") for t in PEOPLE}
    values={t:Fraction(v["Q"]["covered"]-v["2"]["covered"],5) for t,v in table.items()}
    def gap(arm):
        return sum((v if t in arm else -v) for t,v in values.items())/3
    d=gap(z["T"])
    assignments=list(itertools.combinations(PEOPLE,3))
    tail=sum(gap(v)>=d for v in assignments)
    assert tail==z["primary"]["tail"] and d==Fraction(z["primary"]["net"],15)
    result=dict(contrast=str(d),tail=tail,active_counts={k:matrix(k)[2].shape[1] for k in ("P","Q","R")})
    save("check-summary.json",result)
    print(result)
if __name__=="__main__":
    if sys.argv[1:]==["summary"]:contrast()
    else:
        data={k:matrix(k) for k in ("P","Q","R")}
        for t in sys.argv[1:]:
            assert t in PEOPLE
            v=measure(t,data)
            save("check-"+t+".json",v)
            print(t,v)
