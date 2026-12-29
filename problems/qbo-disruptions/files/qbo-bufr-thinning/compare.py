"""Matched-profile thinning experiment. Wind components are eastward, m/s."""
from collections import defaultdict
from bisect import bisect_left
from datetime import timedelta
from math import log
from pathlib import Path
from statistics import fmean,median
import sys
from stations import SLOTS,read,save,combine,collapse,component


def bracket(prof,target):
    if target in prof:
        return target,target
    ps=sorted(prof)
    i=bisect_left(ps,target)
    if 0<i<len(ps):
        return ps[i-1],ps[i]


def interp(p1,p2,u1,u2,p,linear=False):
    assert 0<p1<=p<=p2
    if p1==p2:
        return u1
    w=(p-p1)/(p2-p1) if linear else log(p/p1)/log(p2/p1)
    return (1-w)*u1+w*u2


def estimate(prof,target,linear=False,limit=100):
    b=bracket(prof,target)
    if b is None or b[1]-b[0]>limit:
        return None
    a,c=b
    return interp(a,c,prof[a],prof[c],target,linear)


def measure(high,low,p,linear=False,mode="mean",limit=100):
    h=collapse(high,mode)
    b=bracket(low,p)
    full=estimate(h,p,linear,limit)
    if b is None or full is None:
        return None
    a,c=b
    x,y=[estimate(h,u,linear,limit) for u in b]
    if x is None or y is None:
        return None
    thin=interp(a,c,x,y,p,linear)
    raw=interp(a,c,low[a],low[c],p,linear)
    return dict(full=full,thin=thin,igra=raw,thin_full=thin-full,
                igra_thin=raw-thin,igra_full=raw-full,abs_thin_full=abs(thin-full),
                abs_igra_thin=abs(raw-thin),abs_igra_full=abs(raw-full))


def valid(t):
    return [v for v in t if v is not None]


def strata(rows):
    days=defaultdict(list)
    for d,h in rows:
        days[d].append(h)
    for group in ["day","flight","00","12","double","single"]:
        blocks=[]
        for d,hs in sorted(days.items()):
            if group=="double" and len(hs)!=2:
                continue
            if group=="single" and len(hs)!=1:
                continue
            if group in ("00","12"):
                if int(group) in hs:
                    blocks.append([(d,int(group))])
            elif group=="flight":
                blocks.extend([[(d,h)] for h in hs])
            else:
                blocks.append([(d,h) for h in hs])
        if blocks:
            yield group,blocks


def average(data,blocks,key):
    return fmean(fmean(data[x][key] for x in unit) for unit in blocks)


def summary(data):
    for style,blocks in strata(data):
        allkeys=[x for unit in blocks for x in unit]
        result=dict(rule=style,flights=len(allkeys),days=len({d for d,h in allkeys}))
        for k in next(iter(data.values())):
            result[k]=average(data,blocks,k)
        if "thin" in result:
            assert abs(result["igra_full"]-result["thin_full"]-result["igra_thin"])<2.e-13
        yield result


def compare(data,p):
    configs=[("main",False,"mean",100),("linear",True,"mean",100),
             ("first",False,"first",100),("last",False,"last",100),
             ("narrow",False,"mean",30),("wide",False,"mean",200)]
    for name,linear,mode,gap in configs:
        scored={}
        for slot,(hs,ls) in data.items():
            low=collapse(ls)
            if not {3000,5000}.issubset(low):
                continue
            v=measure(hs,low,p,linear,mode,gap)
            if v:
                scored[slot.day,slot.hour]=v
        yield name,scored


def dropped(data,p):
    for start in range(1,27):
        chosen={s:v for s,v in data.items() if not start<=s[0]<start+5}
        for row in summary(chosen):
            if row["rule"] in ("day","double"):
                yield dict(level=p//100,first=start,last=start+4,**row)


def previous(old):
    return {(int(t["date"][-2:]),int(t["hour"])):t for t in read(old/"november.csv")
            if t["site"]=="SNM00048698"}


def analyze(meta,joint,old,out):
    save(out,"metadata",meta)
    assert len(joint)==60 and all(t["candidates"]==1 for t in meta)
    ref=previous(old)
    assert len(ref)==60
    report=[]
    values=[]
    cuts=[]
    cross=[]
    daily=[]
    for p in (4500,4000):
        label=str(p//100)
        cases=dict(compare(joint,p))
        base=cases["main"]
        native={}
        alligra={}
        paired={}
        for d,(hs,ls) in sorted(joint.items()):
            key=d.day,d.hour
            h,l=collapse(hs),collapse(ls)
            t=ref[key]
            assert int(t["complete"])==int({3000,5000}.issubset(l))
            a=bracket(h,p)
            b=bracket(l,p)
            f=estimate(h,p)
            g=estimate(l,p,limit=2000)
            assert bool(t["available"+label])==(g is not None)
            if g is not None:
                assert abs(g-float(t["available"+label]))<5.01e-9
                assert abs((b[1]-b[0])/100-float(t["width"+label]))<1.e-9
            if f is not None:
                native[key]={"wind":f}
            if g is not None and int(t["complete"]):
                alligra[key]={"wind":g}
            both=measure(hs,l,p)
            if both is not None:
                paired[key]=both
            coarse=estimate({v:l[v] for v in (3000,5000) if v in l},p,limit=2000)
            report.append(dict(day=d.day,hour=d.hour,level=p//100,
                               at30=int(3000 in l),at50=int(5000 in l),main=int(key in base),
                               raw_lo=a[0]/100 if a else None,raw_hi=a[1]/100 if a else None,
                               low_lo=b[0]/100 if b else None,low_hi=b[1]/100 if b else None,
                               full=f,thin=both["thin"] if both else None,igra=g,coarse=coarse,
                               thin_full=both["thin_full"] if both else None,
                               igra_thin=both["igra_thin"] if both else None))
        for name,group in list(cases.items())+[("local",paired)]:
            for r in summary(group):
                values.append(dict(level=p//100,setting=name,**r))
        for name,group in (("all_bufr",native),("old_igra",alligra),
                           ("endpoints",{(r["day"],r["hour"]):{"wind":r["coarse"]}
                                         for r in report if r["level"]==p//100 and r["main"]})):
            for r in summary(group):
                cross.append(dict(level=p//100,setting=name,**r))
        cuts.extend(dropped(base,p))
        for day in range(1,31):
            onday=[x for x in base if x[0]==day]
            if onday:
                daily.append(dict(level=p//100,day=day,flights=len(onday),
                                  **{k:fmean(base[x][k] for x in onday)
                                     for k in ("full","thin","igra","thin_full","igra_thin")}))
    for dest,z in [("profiles",report),("matched",values),("coverage",cross),
                   ("delete",cuts),("daily",daily)]:
        save(out,dest,z)
    for r in values:
        if r["setting"] in ("main","local") and r["rule"] in ("day","double","flight"):
            print(r["level"],r["setting"],r["rule"],r["flights"],r["days"],
                  *(round(r[q],6) for q in ("full","thin","igra","thin_full","igra_thin")))
    for r in cross:
        if r["rule"]=="day":
            print(r)


def controls():
    assert component(90,5)==-5 and component(270,5)==5
    assert component(-8888,1) is None and component(42,-9999) is None
    assert estimate({4400:3,4600:5},4500) is None
    assert estimate({4400:3,4600:5},4300,limit=2000) is None
    d={4200:4,4500:-7,4800:6}
    z=measure(list(d.items()),{4200:4,4800:6},4500)
    assert z["full"]==-7 and z["thin"]>0 and z["igra_thin"]==0
    for f in [lambda x:1.,lambda x:3*log(x)-8]:
        u={x:f(x) for x in d}
        r=measure(list(u.items()),{4200:u[4200],4800:u[4800]},4500)
        assert abs(r["thin_full"])<1.e-13


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    controls()
    a,b,old,out=map(Path,sys.argv[1:5])
    analyze(*combine(a,b),old,out)
