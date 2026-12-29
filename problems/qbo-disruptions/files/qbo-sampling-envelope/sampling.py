"""Deterministic sensitivity analysis for matched Singapore wind observations."""
from collections import defaultdict
from datetime import datetime
from math import fsum, radians, sin
from pathlib import Path
from statistics import fmean
import gzip
import json
import sys

import numpy as np

from series import HIGH,LOW,MONTHS,slots
from stations import save
from compare import estimate,bracket

FIELDS = ("full","thin","igra")
EXTRA = ("endpoints",)
P0,P1 = 3000,5000


def load(cache,month):
    with gzip.open(cache/(month+".json.gz"),"rt",encoding="utf8") as f:
        data=json.load(f)
    assert data["month"]==month and data["igra"]==LOW[month] and data["archive"]==HIGH[month]
    rec={}
    for iso,h,l,info in data["records"]:
        t=datetime.fromisoformat(iso)
        assert t not in rec
        rec[t]=(h,l,info)
    assert sorted(rec)==slots(month)
    return rec,data["stats"]


def winds(raw):
    a=defaultdict(list)
    for p,d,v in raw:
        assert 0<=d<=360 and v>=0
        a[p].append(0. if d%180==0 else -(v/10)*sin(radians(d)))
    return {p:fsum(a[p])/len(a[p]) for p in a}


def reduced(h,l):
    return {p:estimate(h,p) for p in sorted(l)}


def at(h,l,t,p):
    b=bracket(l,p)
    source=estimate(h,p)
    if b is None or source is None or any(t[u] is None for u in b):
        return
    a,c=b
    ret=dict(full=source, thin=estimate({a:t[a],c:t[c]},p,limit=P1-P0),
             igra=estimate(l,p,limit=P1-P0))
    if P0 in l and P1 in l:
        ret["endpoints"]=estimate({P0:l[P0],P1:l[P1]},p,limit=P1-P0)
    return ret


def profile_set(rec,p):
    out={}
    diag=[]
    for slot,(high,low,meta) in sorted(rec.items()):
        h,l=winds(high or []),winds(low)
        t=reduced(h,l)
        v=at(h,l,t,p)
        strict=bool(v and "endpoints" in v)
        variant="main" if strict else "relaxed" if v else "unavailable"
        row=dict(date=slot.date().isoformat(),hour=slot.hour,hPa=p//100,
                 match=meta["matched"],at30=int(P0 in l),at50=int(P1 in l),variant=variant,
                 exact_high=int(p in h),exact_igra=int(p in l))
        b=bracket(l,p)
        row["bracket_hPa"]=((b[1]-b[0])/100 if b else "")
        for x in FIELDS+EXTRA:
            row[x]=v.get(x,"") if v else ""
        diag.append(row)
        if v:
            out[slot]=v
    return out,diag


def pool(ids):
    d=defaultdict(list)
    for t in sorted(ids):
        d[t.day].append(t)
    return d


def rules(keys,days):
    g=pool(keys)
    pairs=[b for b in g.values() if len(b)==2]
    assert len(pairs)>5 and all(len(b) in (1,2) for b in g.values())
    yield "day",list(g.values())
    yield "flight",[[s] for s in sorted(keys)]
    for h in (0,12):
        yield f"h{h:02d}",[[s] for s in sorted(keys) if s.hour==h]
    yield "double",pairs
    for i in range(1,days-3):
        for name,bins in (("day",list(g.values())),("double",pairs)):
            kept=[b for b in bins if not i<=b[0].day<i+5]
            assert kept
            yield f"{name}_omit_{i:02d}", kept


def weights(ids,days):
    labels=[]
    w=[]
    for rule,groups in rules(ids,days):
        assert groups
        mass={t:1/(len(groups)*len(group)) for group in groups for t in group}
        row=[mass.get(t,0.) for t in ids]
        assert abs(fsum(row)-1)<2e-15
        labels.append((rule,len(mass),len({t.day for t in mass})))
        w.append(row)
    assert len(labels)==5+2*(days-4)
    return labels,np.asarray(w)


def matrices(data,fields,month):
    keys=sorted(data)
    labels,w=weights(keys,len(slots(month))//2)
    values=np.array([[data[t][k] for k in fields] for t in keys])
    return labels,w @ values


def trim(daily,duration):
    """Least number of observed means to delete for the opposite strict sign.
    For calendar blocks count the observed means removed, then the total span.
    """
    items=list(sorted(daily))
    n=len(items)
    s=fsum(daily.values())
    assert abs(s)>1e-10
    sign=1 if s>0 else -1
    order=sorted(items,key=lambda i:(-sign*daily[i],i))
    def flip(delset):
        remain=[daily[i] for i in items if i not in delset]
        return sign*fsum(remain)<0
    keep=n//2
    free=""
    for k in range(1,keep+1):
        gone=set(order[:k])
        if flip(gone):
            free=k
            break
    trials=[]
    for a in range(1,duration+1):
        for b in range(a,duration+1):
            block={i for i in items if a<=i<=b}
            if 0<len(block)<=keep and flip(block):
                trials.append((len(block),b-a+1,a,b))
    opt=min(trials) if trials else ("","","","")
    return dict(eligible=n,cap=keep,any_count=free,
                days_removed=" ".join(map(str,sorted(order[:free]))) if free!="" else "",
                block_count=opt[0],calendar_span=opt[1],start=opt[2],end=opt[3])


def protocol_summary(data,month,p,case,fields):
    labels,Y=matrices(data,fields,month)
    protocol=[]
    for (name,n,d),vv in zip(labels,Y):
        row=dict(month=month,hPa=p//100,sample=case,rule=name,flights=n,days=d)
        row.update(zip(fields,vv))
        row["endpoints"]=row.get("endpoints","")
        protocol.append(row)
    # Independently re-evaluate aggregate means by direct grouping.
    for r,(_,groups) in zip(protocol,rules(data,len(slots(month))//2)):
        for key in fields:
            direct=fmean(fmean(data[t][key] for t in g) for g in groups)
            assert abs(direct-r[key])<1e-12
    spread=[]
    trimrows=[]
    selectors=[]
    daily=pool(data)
    for k,field in enumerate(fields):
        values=Y[:,k]
        d={day:fmean(data[t][field] for t in ids) for day,ids in daily.items()}
        lo,hi=0.,0.
        for day,ids in daily.items():
            a=min(ids,key=lambda t:data[t][field])
            b=max(ids,key=lambda t:data[t][field])
            low=data[a][field]
            high=data[b][field]
            lo+=low
            hi+=high
            selectors.append(dict(month=month,hPa=p//100,sample=case,series=field,
                                  day=day,count=len(ids),mean=d[day],low=low,high=high,
                                  low_hour=a.hour,high_hour=b.hour))
        lo/=len(daily)
        hi/=len(daily)
        assert abs(values[0]-fmean(d.values()))<1.e-12
        assert abs((lo+hi)/2-values[0])<1.e-12
        # Remove one flight, including its day if that day is now empty.
        leave=[]
        for t in sorted(data):
            tmp=d.copy()
            kept=[data[s][field] for s in daily[t.day] if s!=t]
            if kept:
                tmp[t.day]=fmean(kept)
            else:
                del tmp[t.day]
            leave.append(fmean(tmp.values()))
        head=dict(month=month,hPa=p//100,sample=case,series=field)
        summary=dict(**head,flights=len(data),days=len(daily),paired=labels[4][2],
                     day=values[0],flight=values[1],h00=values[2],h12=values[3],
                     double=values[4],protocols=len(labels),nonnegative=int(sum(values>=0)),
                     protocols_min=min(values),argmin=labels[int(np.argmin(values))][0],
                     protocols_max=max(values),argmax=labels[int(np.argmax(values))][0],
                     daily_low=lo,daily_high=hi,leave_min=min(leave),leave_max=max(leave),
                     leave_opposite=sum(v*values[0]<0 for v in leave))
        spread.append(summary)
        trimrows.append(dict(**head,**trim(d,len(slots(month))//2)))
    return protocol,spread,trimrows,selectors


def analyze(cache,out,months=MONTHS):
    pilots=[]
    profiles=[]
    allrules=[]
    summary=[]
    deletion=[]
    selector=[]
    metadata=[]
    stats=[]
    for m in months:
        records,totals=load(cache,m)
        with gzip.open(cache/(m+".json.gz"),"rt",encoding="utf8") as f:
            pilots.extend(json.load(f)["pilots"])
        assert all(v["candidates"]==1 and v["matched"] for h,l,v in records.values())
        stats.append(dict(month=m,archive=HIGH[m],igra=LOW[m],**totals))
        metadata.extend(dict(month=m,day=s.day,hour=s.hour,**z) for s,(h,l,z) in records.items())
        for p in (4500,4000):
            allset,diag=profile_set(records,p)
            profiles.extend(diag)
            main={t:v for t,v in allset.items() if "endpoints" in v}
            for label,sample,fields in [("main",main,FIELDS+EXTRA),("relaxed",allset,FIELDS)]:
                a,b,c,d=protocol_summary(sample,m,p,label,fields)
                allrules.extend(a)
                summary.extend(b)
                deletion.extend(c)
                selector.extend(d)
                if p==4500:
                    changes=[(v["full"]*v["thin"]<0,v["thin"]*v["igra"]<0) for v in sample.values()]
                    print(m,label,len(sample),"flips",sum(x for x,y in changes),sum(y for x,y in changes))
                    for r in b:
                        print(r["series"],r["days"],r["paired"],*(round(float(r[k]),4) for k in
                              ("day","double","protocols_min","protocols_max","daily_low","daily_high")))
    for name,data in [("flights",metadata),("inputs",stats),("point",profiles),("rules",allrules),
                      ("summary",summary),("trim",deletion),("selectors",selector)]:
        save(out,name,data)
    if pilots:
        save(out,'pilots',pilots)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Use normal assertion checks")
    analyze(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or MONTHS)
