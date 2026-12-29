"""Prospective test and feedback. Read all submitted source before running.
Uses NumPy plus standard library. CLI runs from the data directory."""
from pathlib import Path
import sys, json, hashlib, math, time
import numpy as np
here = Path(__file__).resolve().parent
if str(here) not in sys.path:
    sys.path.insert(0,str(here))
from build import build, CUTS, starts, LIVE, END

METHODS = ("recent", "day", "median", "clock", "analog")
STAGES = {1:(7200,7920),2:(7920,8640),"D":(8640,10065),"U":(LIVE,END)}

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def load(name,key):
    checked = json.loads(Path("reviewed.json").read_bytes())
    path = Path(name+".py")
    b = path.read_bytes()
    assert hashlib.sha256(b).hexdigest() == checked[path.name], name
    ns = {}
    exec(compile(b.decode("utf-8-sig"),path.name,"exec",dont_inherit=True),ns)
    return ns[key]

def value(v):
    a=np.asarray(v)
    if a.shape!=() or not np.isfinite(float(v)):
        raise ValueError(repr(v)[:70])
    return float(v)

def phase(j,i):
    return np.abs((np.asarray(j)-i+720)%1440-720)<=60

def features(x,i):
    a = x[i-20:i-5,:6]
    assert a.shape==(15,6)
    return np.concatenate((a.mean(0),a[-1]-a[0],
                        [np.sin(i*2*np.pi/1440),np.cos(i*2*np.pi/1440)]))

class Panel:
    def __init__(self,x,measure):
        self.x=x
        self.measure=measure
        self.good=np.array(starts(x,0,len(x)),dtype=int)
        self.labels=np.array([self.get(i) for i in self.good])
        assert len(self.labels[self.good<7200])==465
        self.scale=float(np.std(self.labels[self.good<7200]))
        if self.scale<=1.e-6:
            raise ValueError("degenerate question")
        self.feat=np.array([features(x,i) if i>=30 else np.zeros(14) for i in self.good])

    def get(self,i):
        b=self.x[i:i+15,:6].copy()
        assert b.shape==(15,6)
        b.flags.writeable=False
        return value(self.measure(b))

    def clock(self,i,n):
        eligible=self.good+15<=n
        g=eligible & phase(self.good,i)
        return float(np.median(self.labels[g if g.any() else eligible]))

    def ordinary(self,i):
        assert i>=7200 and i%15==0
        stop=i-5
        eligible=self.good+15<=stop
        med=float(np.median(self.labels[eligible]))
        mask=eligible & (self.good>=30)
        near=med
        if mask.any():
            f=self.feat[mask]
            s=f.std(0)
            diff=(f-features(self.x,i))/np.where(s==0,1,s)
            sel=np.argsort(np.sum(diff**2,axis=1),kind="stable")[:17]
            near=float(np.median(self.labels[mask][sel]))
        return [self.get(i-20),self.get(i-1440),med,self.clock(i,stop),near]

    def points(self,stage):
        lo,hi=STAGES[stage]
        assert hi<=len(self.x)
        return self.good[(self.good>=lo)&(self.good<hi)]

    def y(self,I):
        j=np.searchsorted(self.good,I)
        assert np.array_equal(self.good[j],I)
        return self.labels[j]

def predict(f,h,m,k):
    a=h.copy()
    a.flags.writeable=False
    pred,abl=f(a,m,k)
    return [value(pred),value(abl)]

def stats(pred,y,scale):
    e=np.asarray(pred)-np.asarray(y)
    assert e.shape==np.asarray(y).shape and np.isfinite(e).all()
    return dict(mae=float(abs(e).mean()),bias=float(e.mean()),standard=float(abs(e).mean()/scale))

def mentor(tag):
    return tag if tag[0]=="Z" else "Z"+str((int(tag[1:])+1)//2)

def metrics(tag,stage,x):
    out={}
    f=load(f"{tag}_m{stage}","predict")
    for k,key in enumerate(("q","r") if tag[0]=="Z" else ("q",)):
        m=load(f"{mentor(tag)}_{key}","measure")
        p=Panel(x,m)
        I=p.points(stage)
        y=p.y(I)
        t0=time.perf_counter()
        pred=np.array([predict(f,x[:i-5],m,k) for i in I])
        seconds=time.perf_counter()-t0
        assert np.array_equal(predict(f,x[:I[0]-5],m,k),pred[0])
        a=np.column_stack((pred,np.array([p.ordinary(i) for i in I])))
        names=("main","alternative")+METHODS
        z={name:round(stats(col,y,p.scale)["standard"],7) for col,name in zip(a.T,names)}
        z.update(n=len(I),scale=round(p.scale,8))
        out[key]=z
        np.savetxt(f"{tag}_{key}_v{stage}.csv",np.column_stack((I,y,a)),delimiter=",",
                 comments="",header="start,true,"+",".join(names),fmt="%.17g")
        print(f"{tag} {key} took {seconds:.3f}s",file=sys.stderr)
    return out

if __name__=="__main__":
    stage=int(sys.argv[1])
    assert stage in (1,2)
    # Include labels only up to the current feedback cutoff.
    x=build()[:STAGES[stage][1]]
    for tag in sys.argv[2:]:
        print(tag,json.dumps(metrics(tag,stage,x)),flush=True)
