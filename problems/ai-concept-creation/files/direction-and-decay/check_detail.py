"""Alternative grouping and projection for L44, plus post-result decomposition."""
from pathlib import Path
import numpy as np
from math import log,exp,fsum,sqrt
import csv,hashlib,json,itertools

def dot(x,y):
    return fsum(a*b for a,b in zip(x,y,strict=True))
def delta(x,y):
    return [a-b for a,b in zip(x,y,strict=True)]
def norm(x):
    return dot(x,x)
def project(y):
    # Uncentered log frequencies span the same polynomials.
    t=list(map(log,[.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857]))
    a=np.stack([[u**k for k in range(4)] for u in t])
    p=np.asarray(y)-a@np.linalg.lstsq(a,y,rcond=None)[0]
    assert abs(p@a).max()<1.e-10
    return p.tolist()

def load():
    def read(f):return json.loads(Path(f).read_bytes())
    for name,h in read("followup-lock.json")["sha256"].items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h
    a={}
    for tag in ("train","v1","v2","B"):
        path=Path("panels",tag+".csv")
        assert hashlib.sha256(path.read_bytes()).hexdigest()==read("panels.json")[tag]["sha256"]
        with path.open(encoding="ascii") as f:
            for row in list(csv.reader(f))[1:]:
                v,h,c,t,*y=map(float,row)
                z=a.setdefault((c,t),{})
                assert v not in z
                z[v]=tag,project(y)
    out={}
    for k in sorted(a):
        row=a[k]
        vs=sorted(row)
        actual=[v for v in vs if row[v][0]!="B"]
        if len(actual)==3:
            assert vs[:3]==actual
            out[k]=(vs,[row[v][1] for v in vs])
    assert len(out)==15 and sum(len(v)==4 for v,y in out.values())==14
    return out,read("detail.json")

def tests():
    # Equal lengths, different direction, positive middle projection.
    a=b=[1.,0.]
    c=[.8,.6]
    assert abs(norm(c)-1.)<1.e-15
    assert dot(b,delta(a,c))>0 and norm(delta([.8,0.],c))<norm(delta(b,c))
    # Constant true detail with independent signed unit errors.
    terms=[]
    for base in ([1.,1.,1.],[1.25,1.,.75]):
        vals=[]
        for signs in itertools.product((-1,1),repeat=3):
            v=[u+s for u,s in zip(base,signs)]
            vals.append([r*(v[0]-v[2]) for r in v])
        terms.append([fsum(z)/8 for z in zip(*vals)])
    assert terms==[[1.,0.,-1.],[1.625,.5,-.625]]
    return terms

def main():
    checks=[]
    def close(u,v):
        checks.append(abs(u-v))
        assert checks[-1]<1.e-9
    data,report=load()
    groups=[];terms=[];effects={}
    for (c,t),(speeds,rows) in data.items():
        if len(rows)==4:
            a,b,g=rows[1:]
            step=log(speeds[3]/speeds[1])
            whole=dot(b,delta(a,g))/step
            length=(norm(a)-norm(g))/(2*step)
            spacing=(norm(delta(g,b))-norm(delta(a,b)))/(2*step)
            close(length+spacing,whole)
            groups.append(dict(chord=c,angle=t,amount=whole,energy=length,spacing=spacing,
                squares=[norm(x) for x in rows],cosine=dot(b,g)/sqrt(norm(b)*norm(g))))
    for s,start in (("early",0),("late",1)):
        eligible=[(u,v) for u,v in data.values() if len(u)>=3+start]
        for j in range(3+start):
            x=[];w=[]
            for u,v in eligible:
                d=delta(v[start],v[start+2])
                x.append(dot(d,v[j])/log(u[start+2]/u[start]))
                w.append(norm(v[j]))
            target=report[s][str(j+1)]
            for a,b in zip(x,target["numerator"],strict=True):close(a,b)
            for a,b in zip(w,target["denominator"],strict=True):close(a,b)
            close(fsum(x)/fsum(w),target["raw"])
            assert sum(a>0 for a in x)==target["positive"]
            if s=="early":
                alpha=max(0.,min(1.,fsum(x)/(fsum(w)+.15)))
                close(alpha,target["clipped"])
                if j==1:terms=x
                for method,factor in (("shrink",alpha),("zero",None),("keep",0.),("reverse",-alpha)):
                    vals=[]
                    for u,v in data.values():
                        if len(u)==3:continue
                        m=0. if factor is None else exp(-factor*log(u[-1]/u[-2]))
                        vals.append(fsum((m*a-b)**2 for a,b in zip(v[-2],v[-1]))/8.)
                    y=report["scores"][str(j+1)]
                    for a,b in zip(vals,y["rows"][method],strict=True):close(a,b)
                    close(fsum(vals)/len(vals),y["loss"][method])
                    if j==1:effects[method]=vals
    obs=abs(fsum(terms))
    count=sum(abs(obs-2*fsum([x for j,x in enumerate(terms) if (k>>j)&1]))>=obs-1e-12 for k in range(1<<len(terms)))
    # The old middle coefficient is positive, so obs equals the signed total.
    assert fsum(terms)>0 and count==report["old_flips"]
    squares=np.array([e["squares"] for e in groups])
    denominator=sum(squares[:,2])
    scalar={k:fsum(e[k] for e in groups)/denominator for k in ("amount","energy","spacing")}
    smaller=(squares[:,3]<squares[:,1])
    signs=np.array([e["amount"]>0 for e in groups])
    held=np.array(effects["keep"]);cut=np.array(effects["shrink"])
    gains=[float(1.-np.delete(cut,j).mean()/np.delete(held,j).mean()) for j in range(len(held))]
    extra=dict(coefficient=scalar,rms=np.sqrt(squares.mean(0)/8).tolist(),
       fourth_below_second=int(sum(smaller)),fourth_below_third=int(sum(squares[:,3]<squares[:,2])),
       positive_and_not_smaller=int(sum(signs & ~smaller)),leave_gain=[min(gains),max(gains)])
    result=dict(controls=tests(),checks=len(checks),max_gap=max(checks),tail=count,diagnostic=extra,groups=groups)
    print({k:v for k,v in result.items() if k!="groups"})
    raw=(json.dumps(result,indent=1,allow_nan=False)+"\n").encode("ascii")
    p=Path("detail-check.json")
    if not p.exists():
        with p.open("xb") as f:f.write(raw)
    assert p.read_bytes()==raw
if __name__=="__main__":main()
