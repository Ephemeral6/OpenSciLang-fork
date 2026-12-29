"""Independent operationalization of the submitted extensions.
All time offsets are zero-based row origins for the first future month.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from audit import avg,rows,windows,program,ordinary,features


def unit(x):
    return np.clip(x,0,1)


def multi(site,k=6):
    r=[i for i in range(288,433-k) if np.isfinite(site[i-12:i+k]).all()]
    return (np.array(r),np.array([site[i-12:i] for i in r]),
             np.array([site[i:i+k] for i in r]))


def verdict(ok,adequate):
    return ("holds" if ok else "fails") if adequate else "unresolved"


def separated(t):
    seen=[]
    for i in t:
        if not seen or i-seen[-1]>=12:
            seen.append(int(i))
    return seen


def conditional(y,g,n,margin,strict=False):
    a,b=y[g==1],y[g==-1]
    z=float(a.mean()-b.mean()) if len(a)*len(b) else None
    yes=z is not None and (z>margin if strict else z>=margin)
    return dict(plus=len(a),minus=len(b),means=[avg(a),avg(b)],diff=z,
                verdict=verdict(yes,len(a)>=n and len(b)>=n))


def follow_P1(site):
    t,h,f=multi(site)
    y=(f[:,:,0]-np.minimum.accumulate(f[:,:,0],axis=1)).mean(axis=1)
    lift=(h[:,-1,3:]-h[:,-7:,3:].min(axis=1)).sum(axis=1)/65
    room=(8-h[:,-1,1:3].mean(axis=1))/25
    end=h[:,-1,0]+np.maximum(0,h[:,-1,0]-h[:,-2,0])
    take=(lift>=.5)&(room<.65)
    p=separated(t[take&(end<=-8)])
    q=separated(t[take&(end>=0)])
    g=np.isin(t,p).astype(int)-np.isin(t,q).astype(int)
    return dict(**conditional(y,g,6,4),first=p,second=q)


def follow_P2(site):
    t,h,f=multi(site)
    y=(f[:,:,0]-np.minimum.accumulate(f[:,:,0],axis=1)).max(axis=1)
    a,b,c,d,e=h[:,-1].T
    L=unit(-h[:,:,:3]/10).sum(axis=(1,2))/3
    S=np.maximum(unit((e-h[:,-3,4])/8),unit((e-d+1)/6))
    use=(b< -12)&((b+c)/2< -15)&(L>=6.5)
    i=np.where(use)[0]
    diffs=[]
    for block in np.split(i,np.where(np.diff(t[i])>1)[0]+1):
        low,high=block[S[block]<.25],block[S[block]>=.75]
        if len(low) and len(high) and low[0]<high[0]:
            u,v=low[0],high[0]
            diffs.append([int(t[u]),int(t[v]),float(y[v]-y[u])])
    d=avg([x[2] for x in diffs])
    return dict(events=diffs,mean=d,verdict=verdict(d is not None and d>=5,len(diffs)>=3))


def follow_P3(site,train):
    t,h,f=multi(site,3)
    lo,hi=np.percentile(train,[10,80],axis=0)
    x=unit((h-lo)/(hi-lo))
    a,b,c,d,e=x[:,-1].T
    early=(e-a>.25)&(c<.5)
    flux=np.maximum(x[:,1:,4]-x[:,:-1,0],0)
    def deviation(k):
        D=(x[:,-1]-x[:,-1-k]).sum(1)
        F=flux[:,-k:].sum(1)
        return np.clip((D-F)/(.30+F),-.85,.60)
    r=(deviation(1)+deviation(2))/2
    y=((f[:,1:3,0]-lo[0])/(hi[0]-lo[0])-x[:,-1,2:4]).mean(axis=1)
    groups=np.where(early,np.where(r>0,1,-1),0)
    v=conditional(y,groups,6,0,True)
    v["spaced"]=[separated(t[groups==k]) for k in (1,-1)]
    if min(map(len,v["spaced"]))<3:
        v["verdict"]="unresolved"
    return v


def follow_P4(site,train):
    fn=program("P4_v1.py",train)
    tr=features(windows(train,0,len(train)),fn)
    q=features(windows(site,288,len(site)),fn)
    r=ordinary(tr,q)["ridge_100"]
    def within(x):
        return float(sum((q["g"]==i).mean()*np.var(x[q["g"]==i]) for i in (-1,1)))
    p,b=within(q["y"]-q["p"]),within(q["y"]-r)
    n=[int(sum(q["g"]==i)) for i in (1,-1)]
    return dict(groups=n,actual=p,ridge=b,verdict=verdict(p<b,min(n)>=6))


def follow_H2(site):
    t,h,f=multi(site,3)
    x=h[:,-1]
    r=x[:,4]-h[:,:,4].min(1)
    use=(x[:,0]<-10)&(x[:,2]<-18)
    g=np.where(use&(r>12),1,np.where(use&(r<2),-1,0))
    def shear(x):
        return x[:,2]-.5*(x[:,0]+x[:,4])
    now=conditional(-shear(x),g,5,0,True)
    later=conditional(shear(f[:,2]),g,5,4)
    return dict(negative_current_shear=now,later=later,
                verdict=verdict(now["verdict"]==later["verdict"]=="holds",
                   now["verdict"]!="unresolved"))


def transitions(sites,hist=12):
    rise=[]
    events=[]
    for name,site in sites.items():
        for t in range(288,432):
            if not np.isfinite(site[t+1-hist:t+1]).all():
                continue
            if t+3<432 and np.isfinite(site[t+1:t+4]).all():
                if site[t-1,4]<-5<=site[t,4] and site[t,1]<-5:
                    gap=site[t:t+4,3]-site[t:t+4,1]
                    score=(gap[1]-gap[0])-.5*(gap[3]-gap[1])
                    rise.append((name,t,float(score)))
            if t+2<432 and np.isfinite(site[t+1:t+3]).all():
                prev=site[t-1,3]-site[t-1,2]
                g=site[t,3]-site[t,2]
                for s in (1,-1):
                    if s*prev<10<=s*g:
                        r=(site[t+2,2]-site[t,2])/g
                        events.append((name,t,s,float(r)))
    med=float(np.median([x[2] for x in rise])) if rise else None
    a=dict(events=rise,median=med,verdict=verdict(med is not None and med>=8,len(rise)>=4))
    if events:
        b=conditional(np.array([v[3] for v in events]),np.array([v[2] for v in events]),1,.35)
        b["events"]=events
    else:
        b=dict(events=[],verdict="unresolved")
    return dict(H1=a,H3=b)


def challenge(root):
    sites={"A":rows(root,0),"B":rows(root,1)}
    train=sites["A"][:240]
    d={"P1":{},"P2":{},"P3":{},"H2":{}}
    for name,q in sites.items():
        for k,fn in (("P1",follow_P1),("P2",follow_P2),("H2",follow_H2)):
            d[k][name]=fn(q)
        d["P3"][name]=follow_P3(q,train)
    d["P4"]={"B":follow_P4(sites["B"],train)}
    d.update(transitions(sites))
    d["fewer_past_rows_sensitivity"]=transitions(sites,hist=2)
    return d

def differential(sites,hist=12):
    events=[]
    for name,site in sites.items():
        def enabled(t):
            return (t>0 and site[t,2]<-18 and site[t,3]<-12
                 and site[t,4]-site[t-1,4]>=10)
        for t in range(288,430):
            if not np.isfinite(site[t-hist+1:t+3]).all():
                continue
            if enabled(t) and (t==288 or not enabled(t-1)):
                z=float(site[t+2,2]-2*site[t+1,2]+site[t,2])
                events.append([name,t,z])
    value=avg([e[2] for e in events])
    return dict(events=events,mean=value,
                verdict=verdict(value is not None and value>=3,len(events)>=4))


def main(root):
    sites={"A":rows(root,0),"B":rows(root,1)}
    z=challenge(root)
    z["H4"]=differential(sites)
    z["fewer_past_rows_sensitivity"]["H4"]=differential(sites,2)
    return z


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    print(json.dumps(main(ap.parse_args().root),indent=1,allow_nan=False))
