"""Hold the proposed question fixed before opening each external panel.
Read after-peak.zh.md for the scope of the paired intervention."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from supply import MONTHS,SATS,archive,save

z=np.arange(-7.,8.)
FILES=("train.csv","dev1.csv","dev2.csv")
def inputs(label):
    if label=="development":
        a=np.vstack([np.loadtxt(f,delimiter=",",skiprows=1) for f in FILES])
        assert len(a)==7*1440-15
        start=960
    else:
        assert label in MONTHS
        a=archive(label)[480:480+8*1440]
        start=480
    b=a.reshape(-1,15,8)
    valid=(b[:,:,6:]==1.).all(axis=(1,2))
    x=b[valid,:,:6].reshape(-1,15,2,3)
    i=15*np.flatnonzero(valid)
    return x,i//1440,(i+start+7)%1440,i//15

def peak(x,m):
    a=m*(np.pi/720.)
    M=np.stack([np.ones_like(a),np.cos(a),np.sin(a)],axis=1)
    c=np.linalg.lstsq(M,x[:,:,:,1].mean(1),rcond=None)[0]
    assert np.min(np.hypot(c[1],c[2]))>1e-6
    return np.arctan2(c[2],c[1])*(720./np.pi)%1440.

def flat(x):
    return x-z[:,None,None]*np.einsum("j,njsd->nsd",z,x)[:,None]/280.

def unit(x):
    r=np.linalg.norm(x,axis=-1,keepdims=True)
    assert np.isfinite(r).all() and r.min()>0
    return r,x/r

def omega(x):
    v=np.linalg.norm(x.mean(1),axis=1,keepdims=True)
    assert v.min()>0
    d=np.diff(1000.*x/v[:,None],axis=1)
    a,b=d[:,:-1],d[:,1:]
    return (2.*np.cross(a,b)[:,:,2].sum(1))/(.26+(a*a+b*b).sum((1,2)))

def turn(x):
    _,u=unit(x)
    d=np.diff(u,axis=1)*1000.
    a,b=d[:,:-1],d[:,1:]
    return (2.*(np.cross(a,b)*u[:,1:-1]).sum((1,2)))/(.26+(a*a+b*b).sum((1,2)))

def project(x):
    r,u=unit(x)
    A=np.concatenate((np.ones_like(r),u,z[:,None]*u),axis=2)
    Q,s,_=np.linalg.svd(A,full_matrices=False)
    keep=s>s[:,0:1]*1e-12
    coeff=np.swapaxes(Q,1,2)@r
    newr=2.*(Q@(coeff*keep[:,:,None]))-r
    good=(newr>0).all((1,2))
    alt=np.where(good[:,None,None],newr*u,x)
    ar,au=unit(alt)
    gaps=np.stack([abs(au-u).max((1,2)),abs(turn(alt)-turn(x)),
        abs(alt.mean(1)-x.mean(1)).max(1),
        abs(np.einsum("j,njd->nd",z,alt-x)/280.).max(1),
        abs(ar.mean((1,2))-r.mean((1,2))),
        abs((ar**2).mean((1,2))-(r**2).mean((1,2)))],axis=1)
    checks=(gaps<=[1e-9,1e-9,1e-8,1e-8,1e-8,1e-6]).all(1)
    a,b=omega(x),omega(alt)
    valid=good&checks
    flips=(np.minimum(abs(a),abs(b))>1e-5)&(a*b<0)&valid
    return dict(positive=good,valid=valid,gaps=gaps,rank=keep.sum(1),first=a,second=b,flips=flips,
                minr=newr.min((1,2)),original=turn(x),changed=turn(alt))

def estimate(b,dd,sel):
    x=b[sel]
    day=dd[sel]
    assert len(x)>0
    r,u=unit(x)
    raw=omega(x)
    eq=omega(u*r.mean(axis=1,keepdims=True))
    ref=2.*r.mean(axis=1,keepdims=True)-r
    ok=(ref>0).all((1,2))
    rx=np.where(ok[:,None,None],ref*u,x)
    reflected=omega(rx)
    return dict(n=len(x),negative=int((raw<0).sum()),equal=int((eq<0).sum()),zeros=int((raw==0).sum()),
        ref_ok=int(ok.sum()),refneg=int(((reflected<0)&ok).sum()),refchange=int(((raw*reflected<0)&ok).sum()),
        minimum_ref=float(ref.min()),refturn=float(np.max(abs(turn(rx)-turn(x)))),
        abs_median=list(map(float,(np.median(abs(raw)),np.median(abs(eq))))),
        daily=[[int((day==k).sum()),int(((day==k)&(raw<0)).sum()),int(((day==k)&(eq<0)).sum())]
             for k in range(int(dd.max())+1)])

def metrics(c,idx):
    assert idx.any()
    hit=idx&c["flips"]
    first=np.flatnonzero(hit)
    ok=idx&c["positive"]
    return dict(n=int(idx.sum()),valid=int((idx&c["valid"]).sum()),nonpositive=int((idx&~c["positive"]).sum()),
        rank7=int((idx&(c["rank"]==7)).sum()),gap_max=np.max(c["gaps"][ok],axis=0).tolist() if ok.any() else None,
        nflip=len(first),first=int(first[0]) if len(first) else None,
        min_length=float(c["minr"][idx].min()))

def analyze(label,fixed):
    x,d,t,slot=inputs(label)
    f=flat(x)
    fit=np.stack([peak(x[d!=q],t[d!=q]) for q in range(d.max()+1)])
    rel=(t[:,None]-fit[d]+720.)%1440.-720.
    early=(t[:,None]-fixed+720.)%1440.-720.
    rows=["slot,day,midpoint,sat,offset,after,negative,equal_negative,rank,positive,valid,flip,omega,other,turn,other_turn,min_r"]
    obs=dict(n=len(x),days=np.bincount(d).tolist(),peaks=fit.tolist(),sat={})
    for j,s in enumerate(SATS):
        a=rel[:,j]
        mask=(a>=0)&(a<120)
        prev=(a>=-120)&(a<0)
        fix=(early[:,j]>=0)&(early[:,j]<120)
        b=f[:,:,j]
        c=project(b)
        r,u=unit(b)
        eq=omega(r.mean(1,keepdims=True)*u)
        record=dict(post=estimate(b,d,mask),before=estimate(b,d,prev),fixed=estimate(b,d,fix),
                    R=estimate(x[:,:,j],d,mask),all=metrics(c,np.ones_like(mask)),selected=metrics(c,mask))
        obs["sat"][s]=record
        for k in range(len(b)):
            vals=[slot[k],d[k],t[k],int(s)]
            labels=[mask[k],c["first"][k]<0,eq[k]<0,c["rank"][k],c["positive"][k],c["valid"][k],c["flips"][k]]
            exact=[c[unit_name][k] for unit_name in ("first","second","original","changed","minr")]
            rows.append(",".join([str(int(i)) for i in vals]+[format(a[k],".17g")]+
                [str(int(q)) for q in labels]+[format(u0,".17g") for u0 in exact]))
    Path("rows-"+label+".csv").write_bytes((chr(10).join(rows)+chr(10)).encode("ascii"))
    return obs

def decision(results):
    out={}
    for name in ("post","R","before","fixed"):
        cells=[results[y]["sat"][s][name] for y in MONTHS for s in SATS]
        p,q=[[a[k]/a["n"] for a in cells] for k in ("negative","equal")]
        g=float(np.mean(p));h=float(np.mean(q))
        out[name]=dict(minimum=min(a["n"] for a in cells),majority=sum(v>.5 for v in p),
                           mean=g,equal=h,gap=g-h)
    a=out["post"]
    ready=a["minimum"]>=40
    out["available"]=ready
    out["passes"]=(a["majority"]>=6 and a["mean"]>=.6 and a["gap"]>=.10) if ready else None
    for group in ("selected","all"):
        counts=[sum(results[y]["sat"][s][group]["nflip"] for s in SATS) for y in MONTHS]
        out[group]=dict(counts=counts,observed=all(n>0 for n in counts))
    return out

def run(dev=False):
    x,d,t,_=inputs("development")
    assert len(x)==648
    fixed=peak(x[d<3],t[d<3])
    a=analyze("development",fixed)
    save("development.json",a)
    print("development",[(s,a["sat"][s]["post"]) for s in SATS])
    if dev:return
    data={ym:analyze(ym,fixed) for ym in MONTHS}
    verdict=decision(data)
    save("outcome.json",dict(fixed=fixed.tolist(),monthly=data,verdict=verdict))
    print(verdict)
if __name__=="__main__":
    assert sys.argv[1:] in (["development"],["external"])
    run(sys.argv[1]=="development")
