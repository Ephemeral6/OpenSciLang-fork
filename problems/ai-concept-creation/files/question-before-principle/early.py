"""Additional, explicitly exploratory tests of the first four notes.
Read the original notes in submissions.json. No choice of these tests changes
the primary gates. Time indices denote the first unobserved row, starting at 0.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from extensions import multi,unit,verdict,separated
from audit import rows,avg,program,windows


def short_lows(x):
    t,h,f=multi(x)
    room=(8.-h[:,-1,1:3].mean(axis=1))/25
    launch=(h[:,-1,3:]-h[:,-7:,3:].min(axis=1)).sum(axis=1)/65
    wait=(unit((-h[:,-8:,2]-5)/15).sum(axis=1)-2)/5
    y=(f[:,:,0]-np.minimum.accumulate(f[:,:,0],axis=1)).mean(axis=1)
    picks=separated(t[(room>=.8)&(launch>=.8)])
    sel=np.isin(t,picks)&(wait<.6)
    return dict(all_starts=picks,short=t[sel].tolist(),outcomes=y[sel].tolist(),
                verdict=verdict(bool(sel.any() and y[sel].mean()>10),sel.sum()>=6))


def rmse(d):
    return float(np.sqrt(np.mean(d*d))) if d.size else None


def estimate(h,w):
    a,b,c,d,e=h[:,-1].T
    duration=unit(-h[:,:,:3]/10).sum((1,2))/3
    offset=np.clip((c-a+e-d+10)/8,-.75,.75)
    r=np.maximum(1/(1+np.exp(5.5-duration-offset)),unit((e-h[:,-3,4])/8)*unit(-b/12))
    g=r*unit((6-w)/26)
    return np.column_stack((np.ones(len(g)),g,(1-g)*unit((e+12)/24)))


def path(x,train):
    t,h,f=multi(x)
    a,b,c,d,e=h[:,-1].T
    mid=np.column_stack(((b+c)/2,(c+d)/2,(d+e)/2,e))
    direct=h[:,-1,1:]
    use=(a< -10)&(e>0)
    def losses(i):
        return [rmse(f[i,:4,0]-u[i]) for u in (mid,direct)]
    ix=np.flatnonzero(use)
    runs=[losses(g) for g in np.split(ix,np.where(np.diff(t[ix])>1)[0]+1) if len(g)]
    pooled=losses(ix)
    good=sum(p<q for p,q in runs)
    z={"windows":len(ix),"midpoint_and_direct":pooled,"event_errors":runs,
       "verdict":verdict(bool(runs and good>len(runs)/2 and pooled[0]<pooled[1]),len(runs)>0)}
    _,hist,fut=zip(*windows(train,0,len(train)))
    hist,series=np.array(hist),np.array(fut)[:,:,0]
    v=estimate(hist,hist[:,-1,1:3].mean(1))
    y=(series-np.minimum.accumulate(series,axis=1)).max(1)
    coef=np.linalg.solve(v.T@v+np.diag([0,.15,.15]),v.T@y)
    fn=program("P2_v1.py",train)[2]
    assert np.allclose([fn(i) for i in hist],np.maximum(0,v@coef))
    for skip in (1,2):
        t,h,f=multi(x,6+skip)
        use=(h[:,-1,0]< -10)&(h[:,-1,4]>0)
        h=h[use]
        seq=f[use,skip:,0]
        y=(seq-np.minimum.accumulate(seq,axis=1)).max(1)
        def errors(j):
            w=h[:,-1,j:j+2].mean(axis=1)
            pred=np.maximum(0,estimate(h,w)@coef)
            return [rmse(seq[:,0]-w),rmse(y-pred)]
        before,after=errors(skip),errors(skip+1)
        z["skip_"+str(skip)]=dict(n=len(y),before=before,after=after,
                 both_improved=bool(len(y) and all(u<v for u,v in zip(after,before))))
    return z


def timing(x,train,k):
    lo,hi=np.percentile(train,[10,80],axis=0)
    z=(x-lo)/(hi-lo)
    times=[]
    ed=[]
    for i in range(292,len(x)-k-4):
        if not np.isfinite(x[i-16:i+5+k]).all():
            continue
        if (z[i-2,4]<.25 and z[i-1,4]-z[i-2,4]>.30 and x[i-1,0]<0
                and (not times or i-times[-1]>=12)):
            times.append(i)
            t=np.arange(i-4,i+6)
            y=x[t[:,None]+np.arange(k),0]
            peak=np.argmax((y-np.minimum.accumulate(y,axis=1)).mean(1))
            ed.append(abs((z[t-1,4:5]-z[t-1,:2]).argmax(0)-peak).tolist())
    err=np.mean(ed,axis=0).tolist() if ed else [None,None]
    return dict(indices=times,absolute_errors=ed,mean=err,
         verdict=verdict(bool(ed and err[1]<err[0]),len(ed)>=8))


def channels(x,train):
    tr=np.arange(12,len(train)-5)
    ev,h,f=multi(x)
    out={}
    for offset in (0,3):
        loss=[]
        for dropped in (1,4):
            ref=np.delete(train[tr-1],dropped,axis=1)
            test=np.delete(h[:,-1],dropped,axis=1)
            bw=.30*ref.std()
            d=((test[:,None,:]-ref[None,:,:])**2).sum(axis=2)
            w=np.exp((d.min(axis=1,keepdims=True)-d)/(8*bw**2))
            pred=w@train[tr+offset,0]/w.sum(1)
            loss.append(float(np.mean((pred-f[:,offset,0])**2)))
        out[str(offset+1)]=loss
    out["verdict"]=verdict(out["1"][0]>out["1"][1] and out["4"][1]>out["4"][0],True)
    return out


def main(root):
    sites={"A":rows(root,0),"B":rows(root,1)}
    train=sites["A"][:240]
    return {s:dict(P1=short_lows(x),P2=path(x,train),
         P3={str(k):timing(x,train,k) for k in (4,8)},P4=channels(x,train))
         for s,x in sites.items()}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    print(json.dumps(main(p.parse_args().root),indent=1,allow_nan=False))
