"""Check signs, protocol means and continuous bands by a separate aggregation route.
Reads only local extracted observations and result tables. Uses no analysis modules.
"""
from collections import defaultdict
from datetime import datetime
from math import cos, radians, log10, fsum
from pathlib import Path
import csv
import gzip
import json
import sys
import numpy as np

P = [30+i/10 for i in range(201)]
KEYS = ("full","thin","igra")


def table(file):
    with file.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def component(raw):
    by=defaultdict(list)
    for p,d,s in raw:
        by[p/100].append(s*.1*cos(radians(d+90)))
    return {p:fsum(v)/len(v) for p,v in by.items()}


def read_wind(series,p,step):
    if p in series:
        return series[p]
    below=max((a for a in series if a<p),default=None)
    above=min((a for a in series if a>p),default=None)
    if below is None or above is None or above-below>step+1.e-10:
        return
    x,y=series[below],series[above]
    if x is None or y is None:
        return
    return (x*log10(above/p)+y*log10(p/below))/log10(above/below)


def make(raw,low):
    f,i=component(raw),component(low)
    t={p:read_wind(f,p,1) for p in i}
    assert all(round(p,1)==p for data in (f,i) for p in data)
    vec=[]
    for p in P:
        vec.append([read_wind(f,p,1),read_wind(t,p,20),read_wind(i,p,20)])
    both=30 in i and 50 in i
    return np.array(vec,dtype=float).T,both


def plans(curves,nd):
    daily=defaultdict(list)
    for d,h in sorted(curves):
        daily[d].append(curves[d,h])
    avg={d:np.mean(v,axis=0) for d,v in daily.items()}
    dbl={d:x for d,x in avg.items() if len(daily[d])==2}
    group=lambda s: np.mean(list(s),axis=0)
    out={"day":group(avg.values()),"double":group(dbl.values()),"flight":group(curves.values())}
    for hour in (0,12):
        out[f"h{hour:02d}"]=group(x for (d,h),x in curves.items() if h==hour)
    for start in range(1,nd-3):
        for leg,src in (("day",avg),("double",dbl)):
            kept=[v for d,v in src.items() if d<start or d>=start+5]
            out[f"{leg}_omit_{start:02d}"]=group(kept)
    return out


def intersect(x,y):
    # Intersect finite unions of intervals; zero endpoints do not add length.
    return [(max(a,c),min(b,d)) for a,b in x for c,d in y if max(a,c)<min(b,d)]


def negative(y):
    spans=[]
    opened=P[0] if y[0]<0 else None
    for i,(a,b) in enumerate(zip(y,y[1:])):
        if (a<0)==(b<0):
            continue
        root=10**((log10(P[i])*b-log10(P[i+1])*a)/(b-a))
        if a<0:
            spans.append((opened,root))
            opened=None
        else:
            opened=root
    if opened is not None:
        spans.append((opened,P[-1]))
    return spans


def stress(curves,k,p):
    # Independently evaluate a worst-case selector at a requested pressure.
    idx=max(j for j in range(200) if P[j]<=p)
    a=log10(p/P[idx])/log10(P[idx+1]/P[idx])
    by=defaultdict(list)
    for (day,h),v in curves.items():
        by[day].append(v[:,idx]*(1-a)+v[:,idx+1]*a)
    best=np.array([np.maximum.reduce(z) for z in by.values()])
    return max(fsum(sorted(serie,reverse=True)[:len(by)-k])/(len(by)-k)
               for serie in best.T)


def run(cache,out):
    old=Path(__file__).resolve().parent.parent/"qbo-bufr-thinning"
    oldrows={(int(r["day"]),int(r["hour"]),int(r["level"])):r for r in table(old/"profiles.csv")}
    selected=table(out/"rules.csv")
    band=table(out/"bands.csv")
    expected=table(out/"worst45.csv")
    byslot=table(out/"point.csv")
    report=[]
    for month,nd in [("201911",30),("201912",31),("202001",31)]:
        with gzip.open(cache/(month+".json.gz"),"rt",encoding="utf8") as f:
            arr=json.load(f)
        rows={}
        for iso,high,low,meta in arr["records"]:
            day=datetime.fromisoformat(iso)
            assert meta["matched"]
            rows[day.day,day.hour]=make(high,low)
        checks=[]
        legacy=[]
        for item in byslot:
            if item["date"].replace("-","")[:6]!=month:
                continue
            pk=int(item["date"][-2:]),int(item["hour"])
            level=int(item["hPa"])
            v,both=rows[pk]
            triple=v[:,P.index(level)]
            ok=np.isfinite(triple).all()
            assert (item["variant"]!="unavailable")==ok
            assert (item["variant"]=="main")==bool(ok and both)
            if ok:
                checks.extend(abs(float(item[name])-x) for name,x in zip(KEYS,triple))
            if month=="201911":
                q=oldrows[pk+(level,)]
                assert (int(q["main"])==1)==bool(ok and both)
                if ok:
                    legacy.extend(abs(float(q[key])-x) for key,x in zip(KEYS,triple))
        rechecked=[]
        for level in (40,45):
            j=P.index(level)
            for sample in ("main","relaxed"):
                data={key:v[:,j] for key,(v,both) in rows.items()
                      if np.isfinite(v[:,j]).all() and (both or sample=="relaxed")}
                computed=plans(data,nd)
                match=[r for r in selected if r["month"]==month and
                       int(r["hPa"])==level and r["sample"]==sample]
                assert len(match)==len(computed)
                for t in match:
                    for name,x in zip(KEYS,computed[t["rule"]]):
                        rechecked.append(abs(float(t[name])-x))
        complete={key:v for key,(v,both) in rows.items() if both and np.isfinite(v).all()}
        allplans=plans(complete,nd)
        errors=[]
        nband=0
        for family in ("day","base5","full"):
            spans=[(30.,50.)]
            for label,v in allplans.items():
                if family=="day" and label!="day" or family=="base5" and "_omit_" in label:
                    continue
                for line in v:
                    spans=intersect(spans,negative(line))
            q=[t for t in band if t["month"]==month and t["source"]=="joint" and t["group"]==family]
            assert len(spans)==int(q[0]["count"])
            for (u,v),rec in zip(spans,q):
                errors.extend([abs(float(rec["low"])-u),abs(float(rec["high"])-v)])
            nband+=1
        stress_err=[]
        bounds=0
        for row in expected:
            if row["month"]!=month:
                continue
            k=int(row["drop"])
            observed=stress(complete,k,45)
            stress_err.append(abs(observed-float(row["max45"])))
            if row["lo"]:
                assert observed<0
                for side in ("lo","hi"):
                    r=float(row[side])
                    if row[side+"_closed"]=="0":
                        stress_err.append(abs(stress(complete,k,r)))
                        delta=1.e-5 if side=="lo" else -1.e-5
                        assert stress(complete,k,r+delta)<0<stress(complete,k,r-delta)
                        bounds+=1
            else:
                assert observed>=0
        err=max(checks+legacy+rechecked+errors+stress_err)
        assert err<1.e-8, (month,err)
        report.append(dict(month=month,scalars=len(checks),max_profile_error=max(checks),
                  previous_values=len(legacy),legacy_error=max(legacy) if legacy else "",
                  protocol_means=len(rechecked),max_protocol_error=max(rechecked),
                  sets=nband,band_error_hPa=max(errors,default=0),
                  stress_roots=bounds,stress_error=max(stress_err)))
        print(report[-1])
    with (out/"audit.csv").open("w",encoding="utf8",newline="") as f:
        cw=csv.DictWriter(f,fieldnames=list(report[0]),lineterminator="\n")
        cw.writeheader()
        cw.writerows(report)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(*map(Path,sys.argv[1:]))
