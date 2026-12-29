"""Compare fixed IGRA stations on the same nominal dates AND hours as Singapore."""
from collections import defaultdict
from math import exp,log,radians,sin
from pathlib import Path
from statistics import fmean,median
from bisect import bisect_left
import csv
import gzip
import json
import sys

import numpy as np
from region import SG,MONTHS,output

DAYS={"201911":30,"201912":31,"202001":31}
VARIANTS=("primary","interior","tight5","available","clocks","within90")
PMAIN=(4500,4000)


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


class Profile:
    def __init__(self,delay,raw):
        self.delay=delay
        by=defaultdict(list)
        for p,d,s in raw:
            u=0. if d%180==0 else -s/10*sin(radians(d))
            by[p].append(u)
        self.y={p:fmean(v) for p,v in by.items()}
        self.p=sorted(self.y)
        self.complete=3000 in by and 5000 in by
        self.interior=any(3000<p<5000 for p in by)

    def value(self,p):
        if p in self.y:
            return self.y[p]
        i=bisect_left(self.p,p)
        if not 0<i<len(self.p):
            return None
        a,b=self.p[i-1],self.p[i]
        return self.y[a]+log(p/a)/log(b/a)*(self.y[b]-self.y[a])

    def width(self,p):
        if p in self.y:
            return 0
        i=bisect_left(self.p,p)
        if 0<i<len(self.p):
            return self.p[i]-self.p[i-1]
        return None


def profiles(cache,station):
    with gzip.open(cache/(station+".json.gz"),"rt",encoding="utf8") as f:
        obj=json.load(f)
    return {m:{key:Profile(lag,raw) for key,(lag,raw) in z.items()} for m,z in obj.items()}


def valid(x,p,mode):
    if mode=="available":
        return x.width(p) is not None
    if not x.complete:
        return False
    if mode=="interior":
        return x.interior
    if mode=="tight5":
        return x.width(p)<=500
    if mode in ("clocks","within90"):
        return x.delay is not None
    assert mode=="primary"
    return True


def common(a,b,p,mode):
    slots=[]
    for h in sorted(set(a)&set(b)):
        x,y=a[h],b[h]
        if not valid(x,p,mode) or not valid(y,p,mode):
            continue
        if mode=="within90" and abs(x.delay-y.delay)>90:
            continue
        slots.append(h)
    return slots


def daily(slots,x):
    tmp=defaultdict(list)
    for h in slots:
        tmp[int(h[:2])].append(x[h])
    return {d:fmean(y) for d,y in tmp.items()}


def average(values):
    return fmean(values) if values else ""


def summary(slots,x,p,month):
    points={k:x[k].value(p) for k in slots}
    assert all(v is not None for v in points.values())
    byday=daily(slots,points)
    doubles=[byday[d] for d in byday if all(f"{d:02d}{h}" in points for h in ("00","12"))]
    leave=[]
    for t in range(1,DAYS[month]-3):
        vals=[v for k,v in byday.items() if not t<=k<t+5]
        if vals:
            leave.append((fmean(vals),t))
    full=average(list(byday.values()))
    high,start=max(leave,default=("",0))
    return dict(day=full,launch=average(list(points.values())),
          h00=average([v for k,v in points.items() if k.endswith("00")]),
          h12=average([v for k,v in points.items() if k.endswith("12")]),
          two=average(doubles),double_days=len(doubles),
          min_delete=min(leave,default=("",0))[0],max_delete=high,max_start=start or "",
          blocks=len(leave),
          stable=int(len(byday)>=10 and full<0 and high<0),
          interior=sum(x[k].interior for k in slots),
          exact=sum(p in x[k].y for k in slots),
          wide=sum(x[k].width(p)>500 for k in slots))


def joint_summary(a,b,p,month,mode):
    slots=common(a,b,p,mode)
    t1=summary(slots,a,p,month)
    t2=summary(slots,b,p,month)
    n=len({h[:2] for h in slots})
    shifts=[abs(a[h].delay-b[h].delay) for h in slots
            if a[h].delay is not None and b[h].delay is not None]
    allown=[h for h in b if valid(b[h],p,mode)]
    own=daily(allown,{h:b[h].value(p) for h in allown})
    ans=dict(sample=mode,hPa=p//100,common=len(slots),days=n,
             qualified=int(n>=10),timed=len(shifts),delta_median=median(shifts) if shifts else "",
             delta_max=max(shifts,default=""),own_days=len(own),own_mean=average(list(own.values())),
             both_negative=int(t1["day"]<0 and t2["day"]<0) if n else "",
             both_stable=int(t1["stable"] and t2["stable"]) if n>=10 else "")
    for code,z in [("sg",t1),("site",t2)]:
        ans.update({code+"_"+k:v for k,v in z.items()})
    return ans


def regions(a,b,month):
    keys=common(a,b,4500,"primary")
    group=sorted({int(k[:2]) for k in keys})
    if len(group)<10:
        return []
    knots=sorted({4000,4500}|{p for table in (a,b) for k in keys for p in table[k].p})
    day=defaultdict(list)
    for k in keys:
        day[int(k[:2])].append(np.array([[source[k].value(p) for p in knots] for source in (a,b)]))
    means=np.array([np.mean(day[d],axis=0) for d in group])
    keep=np.array([[not t<=d<t+5 for d in group] for t in range(1,DAYS[month]-3)])
    assert keep.sum(axis=1).min()>=5
    weights=keep/keep.sum(axis=1)[:,None]
    full=means.mean(axis=0)
    series=np.vstack([full,np.einsum("td,dcp->tcp",weights,means).reshape(-1,len(knots))])
    assert np.isfinite(series).all()
    out=[]
    for name,curves in (("day",full),("omit",series)):
        # Solve all strict inequalities over each segment in log pressure.
        spans=[]
        for j in range(len(knots)-1):
            x,y=curves[:,j],curves[:,j+1]
            if np.any((x>=0)&(y>=0)):
                continue
            start,stop=0.,1.
            if np.any(x>=0):
                bad=x>=0
                start=max(x[bad]/(x[bad]-y[bad]))
            if np.any(y>=0):
                bad=y>=0
                stop=min(x[bad]/(x[bad]-y[bad]))
            if start>=stop:
                continue
            p,q=knots[j],knots[j+1]
            lo=p*exp(start*log(q/p)) if start>0 else p
            hi=p*exp(stop*log(q/p)) if stop<1 else q
            if spans and max(x)<0 and spans[-1][1]==p:
                spans[-1][1]=hi
            else:
                spans.append([lo,hi])
        for p in (4000,4500):
            present=any(l<p<h or (p in (l,h) and max(curves[:,knots.index(p)])<0) for l,h in spans)
            assert present==(max(curves[:,knots.index(p)])<0)
        if spans:
            for i,(lo,hi) in enumerate(spans):
                out.append(dict(rule=name,count=len(spans),segment=i+1,low=lo/100,high=hi/100,
                     at40=int(lo<4000<hi),at45=int(lo<4500<hi)))
        else:
            out.append(dict(rule=name,count=0,segment=0,low="",high="",at40=0,at45=0))
    return out


def results(sites,cache,out):
    sg=profiles(cache,SG)
    table=[]
    bands=[]
    for station in sites:
        if station==SG:
            continue
        data=profiles(cache,station)
        loc=dict(station=station,km=sites[station]["km"],inner=sites[station]["inner"],
                 equatorial=sites[station]["equatorial"])
        for m in MONTHS:
            for p in PMAIN:
                for mode in VARIANTS:
                    v=joint_summary(sg[m],data[m],p,m,mode)
                    table.append(dict(**loc,month=m,**v))
            for c in regions(sg[m],data[m],m):
                bands.append(dict(**loc,month=m,**c))
    output(out,"matched",table)
    output(out,"pressure",bands)
    return table,bands


def condense(table,out):
    dest=[]
    for mode in VARIANTS:
        for p in (45,40):
            sample=[t for t in table if t["hPa"]==p and t["sample"]==mode and t["qualified"]]
            sets=[{r["station"] for r in sample if r["month"]==m} for m in MONTHS]
            common_sites=set.intersection(*sets)
            for scope in ("all","balanced","inner","equatorial"):
                for m in MONTHS:
                    part=[r for r in sample if r["month"]==m and
                          (scope=="all" or (scope=="balanced" and r["station"] in common_sites)
                           or scope in ("inner","equatorial") and int(r[scope]))]
                    total=len(part)
                    vals=[v["site_day"] for v in part]
                    present=[v for v in part if v["sg_double_days"]>0]
                    x=dict(month=m,hPa=p,sample=mode,group=scope,sites=total,
                           pairs=sum(t["common"] for t in part),
                           sg_neg=sum(t["sg_day"]<0 for t in part),
                           site_neg=sum(t["site_day"]<0 for t in part),
                           joint_neg=sum(t["both_negative"] for t in part),
                           stable=sum(t["both_stable"] for t in part),
                           any_double=len(present),
                           double_joint=sum(t["sg_two"]<0 and t["site_two"]<0 for t in present),
                           sg_mean=average([t["sg_day"] for t in part]),site_mean=average(vals),
                           site_min=min(vals,default=""),site_max=max(vals,default=""),
                           mean_km=average([float(t["km"]) for t in part]))
                    dest.append(x)
                    if mode=="primary" and scope in ("all","balanced"):
                        print(m,p,scope,total,x["sg_neg"],x["site_neg"],x["joint_neg"],x["stable"])
    output(out,"groups",dest)


def main(folder,cache):
    sites={r["station"]:r for r in read(folder/"sites.csv")}
    table,bands=results(sites,cache,folder)
    condense(table,folder)
    key={(t["station"],t["month"],t["hPa"]):t for t in table if t["sample"]=="primary"}
    for station,m,p in key:
        v=key[station,m,p]
        if v["qualified"]:
            rows=[s for s in bands if s["station"]==station and s["month"]==m]
            for rule,field in (("day","both_negative"),("omit","both_stable")):
                assert max(t[f"at{p}"] for t in rows if t["rule"]==rule)==v[field]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(Path(sys.argv[1]),Path(sys.argv[2]))
