"""Time-direction study. Evaluate only reviewed Python sources, with one BLAS thread."""
from pathlib import Path
import hashlib,json,sys
import numpy as np

MONTHS=("202512","202603","202606","202609")
TRIALS=tuple("Y"+str(i) for i in range(1,7))
def digest(b):
    return hashlib.sha256(b).hexdigest()
def load(name):
    return json.loads(Path(name).read_bytes())
def write(name,value):
    b=(json.dumps(value,ensure_ascii=False,allow_nan=False,indent=1)+"\n").encode("utf8")
    p=Path(name)
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b,p
def minutes(name):
    a=np.loadtxt(name,skiprows=1,delimiter=",")
    assert a.shape[1]==8 and np.isin(a[:,6:],[0.,1.]).all()
    return a
def win(b,lo,hi,offset):
    v=b[lo:hi].reshape(-1,15,8)
    good=(v[:,:,6:]==1).all((1,2))
    x=np.ascontiguousarray(v[good,:,:6])
    i=lo+15*np.flatnonzero(good)
    assert np.isfinite(x).all()
    return x,(i+offset)%1440,i
def learn(stage):
    chunks=[minutes(f) for f in ("train.csv","dev1.csv","dev2.csv")[:stage]]
    assert list(map(len,chunks))==[7200,1440,1425][:stage]
    a=np.vstack(chunks)
    x,m,_=win(a,0,len(a),960)
    assert len(x)==[465,553,648][stage-1]
    return x,m
def next_set(stage):
    assert stage in (1,2)
    b=minutes("dev"+str(stage)+".csv")
    x,m,_=win(b,0,len(b),960)
    assert len(x)==[88,95][stage-1]
    return x,m
def archive(ym):
    assert ym in MONTHS
    a=np.loadtxt("epn-"+ym+".csv",delimiter=",",skiprows=1)
    assert a.shape==(12960,11) and np.array_equal(a[:,0],np.arange(12960))
    z=a[:,1:].reshape(-1,2,5)
    v=z[:,:,:3].astype(np.float32).astype(np.float64)
    good=(z[:,:,3]==0)&np.isfinite(v).all(-1)&(abs(v).max(-1)<=1024)&(np.linalg.norm(v,axis=2)>0)
    b=np.column_stack([v.reshape(-1,6),good])
    return win(b,480,480+8*1440,0)
def flat(x):
    k=np.arange(-7.,8.)
    return x-k[:,None]*(np.einsum("i,...ij->...j",k,x)/280.)[...,None,:]
def fixed(a):
    c=np.array(a,copy=True,order="C")
    c.setflags(write=False)
    return c
def program(tag,stage):
    assert tag in TRIALS and stage in (1,2,3)
    name=tag+"_m"+str(stage)+".py"
    b=Path(name).read_bytes()
    assert digest(b)==load("reviewed.json")[name]
    g={}
    exec(compile(b,name,"exec",dont_inherit=True),g)
    x,m=learn(stage)
    z=g["build"](fixed(x),fixed(m))
    assert len(z)==2 and all(map(callable,z))
    return dict(main=z[0],other=z[1])
def point(a):
    return "W" if a>1e-10 else ("L" if a< -1e-10 else "T")
def compact(s):
    assert len(s)>0 and not (set(s)-set("WTL"))
    w,t,l=[s.count(k) for k in "WTL"]
    return dict(n=len(s),wins=w,ties=t,losses=l,accuracy=(w+.5*t)/len(s))
def grade(fs,x,m,save=False):
    out={}
    fr=flat(x)
    assert x.shape==fr.shape==(len(m),15,6)
    assert np.allclose(flat(x[:,::-1]),fr[:,::-1],rtol=0.,atol=1.e-12)
    assert np.max(abs(np.einsum("i,nij->nj",np.arange(-7.,8.),fr)))<1.e-9
    for q,b in (("R",x),("F",fr)):
        row={k:[] for k in fs}
        for i,(block,minute) in enumerate(zip(b,m,strict=True)):
            fwd,rev=fixed(block),fixed(block[::-1])
            for k,fn in fs.items():
                a=float(fn(fwd,int(minute),q=="F"))
                c=float(fn(rev,int(minute),q=="F"))
                assert np.isfinite(a) and np.isfinite(c) and np.isfinite(a-c)
                row[k].append(point(a-c))
                if i in (0,1,len(x)-1):
                    assert float(fn(fixed(block[::-1]),int(minute),q=="F"))==c
                    assert float(fn(fixed(block),int(minute),q=="F"))==a
        out[q]={k:compact("".join(r)) for k,r in row.items()}
        if save:
            for k,r in row.items():out[q][k]["order"]="".join(r)
    return out
def feedback(tag,stage):
    return grade(program(tag,stage),*next_set(stage))
def run(tag):
    assert tag in TRIALS
    groups={ym:archive(ym) for ym in MONTHS}
    result={}
    for s in (1,2,3):
        fs=program(tag,s)
        result[str(s)]={ym:grade(fs,x,m,True) for ym,(x,m,i) in groups.items()}
        print(tag,s,["%.5f"%e["F"]["main"]["accuracy"] for e in result[str(s)].values()],flush=True)
    write("results-"+tag+".json",result)
if __name__=="__main__":
    if sys.argv[1]=="feedback":
        stage=int(sys.argv[2])
        for tag in sys.argv[3:]:print(tag,json.dumps(feedback(tag,stage)))
    elif sys.argv[1]=="test":run(sys.argv[2])
    else:raise ValueError("feedback or test")
