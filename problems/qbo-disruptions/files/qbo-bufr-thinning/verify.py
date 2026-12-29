"""Independent unpacking of the parts of template 309052 used in this study.
Edition 3, WMO Table 18, only the pinned uncompressed single-subset data.
"""
from collections import Counter,defaultdict
from datetime import datetime,timedelta
from itertools import groupby
from math import cos,log10,radians,fabs
from pathlib import Path
from statistics import mean,median
import sys
from zipfile import ZipFile
import eccodes as ec
import numpy as np
from stations import raw_messages,read,save,SLOTS


def take(body,loc,width):
    end=loc+width
    a=int.from_bytes(body[loc//8:(end+7)//8],"big")
    return (a>>((-end)%8))&((1<<width)-1)


def unpack(msg):
    def length(i):
        return int.from_bytes(msg[i:i+3],"big")
    assert msg[:4]==b"BUFR" and msg[7]==3 and msg[-4:]==b"7777"
    s2=8+length(8)
    s3=s2+length(s2)
    if msg[s3+7:s3+9]!=bytes([201,52]):
        return
    start=s3+length(s3)+4
    x=msg[start:-4]
    if take(x,0,7)!=48 or take(x,7,10)!=698:
        return
    assert msg[15]&128 and msg[8+10]==18
    ts=117
    assert take(x,112,5)==18
    date=[]
    for width in (12,4,6,5,6,6):
        date.append(take(x,ts,width))
        ts+=width
    launch=datetime(*date)
    n=take(x,322,16)
    fields=[]
    for i in range(n):
        a=338+168*i
        fields.append([take(x,a+offset,width) for offset,width in
                       [(0,15),(15,18),(33,14),(47,17),(147,9),(156,12)]])
    tail=take(x,338+168*n,8)
    return launch,np.asarray(fields,dtype=np.int64),tail


def compare(msg):
    ans=unpack(msg)
    if ans is None:
        return
    launch,raw,tail=ans
    h=ec.codes_new_from_message(msg)
    try:
        ec.codes_set(h,"unpack",1)
        date=datetime(*[int(ec.codes_get(h,k)) for k in
                        ("year","month","day","hour","minute","second")])
        assert date==launch
        n=len(raw)
        assert ec.codes_get(h,"extendedDelayedDescriptorReplicationFactor")==n
        assert ec.codes_get(h,"delayedDescriptorReplicationFactor")==tail
        for col,(name,width,scale,ref) in enumerate([
                ("timePeriod",15,1,-8192),("extendedVerticalSoundingSignificance",18,1,0),
                ("pressure",14,10,0),("nonCoordinateGeopotentialHeight",17,1,-1000),
                ("windDirection",9,1,0),("windSpeed",12,.1,0)]):
            d=ec.codes_get_array(h,name)[:n].astype(float)
            missing=(raw[:,col]==(1<<width)-1)
            actual=(abs(d)>1.e50)|(d==2147483647)
            assert np.array_equal(missing,actual),(name,launch,sum(missing),sum(actual))
            good=~missing
            assert np.max(abs(d[good]-(raw[good,col]+ref)*scale),initial=0)<1.e-7,(name,launch)
    finally:
        ec.codes_release(h)
    return launch,raw


def observation(z):
    t,sig,p,h,a,s=map(int,z)
    if p in (0,16383) or a>360 or s==4095:
        return
    return (p*10,(s/10)*cos(radians(a+90)),t-8192,sig,h-1000)


def stream(archive):
    seen={}
    for member,offset,msg in raw_messages(archive):
        a=compare(msg)
        if a is None:
            continue
        dt,raw=a
        slot=datetime.strptime(member[8:18],"%Y%m%d%H")
        assert abs(dt-slot)<=timedelta(hours=3)
        assert slot not in seen
        seen[slot]=dt,raw
    assert sorted(seen)==SLOTS
    return seen


def coarse(archive):
    records={}
    with ZipFile(archive) as z,z.open("SNM00048698-data.txt") as src:
        for h in src:
            tags=h.decode().split()
            if tags[1:3]>["2019","11"]:
                break
            data=[next(src) for i in range(int(tags[6]))]
            if tags[1:3]!=["2019","11"] or tags[4] not in ("00","12"):
                continue
            slot=datetime(*map(int,tags[1:5]))
            assert slot not in records
            pairs=[]
            for l in data:
                if l[0] not in (49,50):
                    continue
                p,d,s=map(int,[l[9:15],l[40:45],l[46:51]])
                if 3000<=p<=5000 and 0<=d<=360 and s>=0:
                    pairs.append((p,(s/10)*cos(radians(90+d))))
            assert len(dict(pairs))==len(pairs)
            records[slot]=dict(pairs)
    assert sorted(records)==SLOTS
    return records


def wind(v,p):
    lower=[t for t in v if t<=p]
    upper=[t for t in v if t>=p]
    if not lower or not upper:
        return None
    l,r=max(lower),min(upper)
    if l==r:
        return v[l]
    a=log10(r/p)
    b=log10(p/l)
    return (v[l]*a+v[r]*b)/(a+b)


def evaluate(seen,zipfile,out):
    low=coarse(zipfile)
    expected={(int(z["day"]),int(z["hour"]),int(z["level"])):z
              for z in read(out/"profiles.csv")}
    audit=[]
    vals=[]
    scatter=[]
    counts=Counter()
    for slot,(dt,raw) in sorted(seen.items()):
        report=low[slot]
        allobs=[v for v in map(observation,raw) if v]
        assert all(0<=t<=24574 for p,u,t,s,h in allobs)
        peak=min(p for p,u,t,s,h in allobs)
        apex=median([t for p,u,t,s,h in allobs if p==peak])
        usable=[v for v in allobs if 2000<=v[0]<=6000]
        uid=dict(day=slot.day,hour=slot.hour)
        records=defaultdict(list)
        for p,u,t,s,h in usable:
            records[p].append((u,t,s,h))
        full={p:mean(u for u,t,s,h in z) for p,z in records.items()}
        for p in report:
            if p in full:
                z=records[p]
                tagged=[u for u,t,s,h in z if s&(65536|16384|2048)]
                scatter.append(dict(**uid,hpa=p/100,count=len(z),tags=len(tagged),
                                    raw_minus_igra=full[p]-report[p],
                                    tagged_minus_igra=mean(tagged)-report[p] if tagged else None))
        maxdiff=[]
        for p in (4500,4000):
            target=expected[slot.day,slot.hour,p//100]
            y=wind(report,p)
            z=wind(full,p)
            reduced={x:wind(full,x) for x in report}
            available={x:u for x,u in reduced.items() if u is not None}
            g=wind(available,p)
            # For the matched sample re-evaluate using every report level,
            # also requiring exact native readings at each scored target.
            if int(target["main"]):
                assert p in full and g is not None and z is not None and y is not None
                assert {3000,5000}.issubset(report)
                err=max(abs(float(target[k])-w) for k,w in
                        [("full",z),("thin",g),("igra",y)])
                assert err<1.e-9
                maxdiff.append(err)
                counts[p]+=1
            if not target["full"]:
                continue
            if p not in full:
                raise ValueError("native target absent")
            # Chronological sensitivities. Separate the two sides of the time
            # of minimum reported pressure, within the reported frequency grid.
            for label,accept in [("all",lambda t:True),("early",lambda t:t<=apex),
                                 ("late",lambda t:t>apex)]:
                a={}
                for pres,col in records.items():
                    obs=[u for u,t,s,h in col if accept(t)]
                    if obs:
                        a[pres]=mean(obs)
                if p not in a:
                    continue
                lo=[h for h in report if h<=p]
                hi=[h for h in report if h>=p]
                thinned=None
                if lo and hi:
                    nodes={max(lo),min(hi)}
                    if all(wind(a,v) is not None for v in nodes):
                        thinned=wind({v:wind(a,v) for v in nodes},p)
                at=[t for u,t,s,h in records[p] if accept(t)]
                vals.append(dict(**uid,level=p//100,phase=label,readings=len(at),
                                 spread_seconds=max(at)-min(at),main=int(target["main"]),
                                 full=a[p],thin=thinned,igra=y))
        audit.append(dict(**uid,levels=len(raw),winds=len(allobs),
                          elapsed_reversals=sum(a[2]>b[2] for a,b in zip(usable,usable[1:])),
                          exact=sum(p in full for p in report),reported=len(report),
                          min_wind_hpa=peak/100,top_elapsed=apex,
                          checked=len(maxdiff),max_error=max(maxdiff,default=None)))
    assert counts=={4500:46,4000:46}
    print("checked",sum(counts.values()),max(t["max_error"] or 0 for t in audit))
    save(out,"bits",audit)
    save(out,"phases",vals)
    save(out,"same_pressure",scatter)
    effects=[]
    for p in (45,40):
        for phase in ("all","early"):
            for design in ("strict","local"):
                v=[s for s in vals if s["phase"]==phase and s["level"]==p
                   and (s["main"] or design=="local") and s["thin"] is not None]
                days=defaultdict(list)
                for s in v:
                    days[s["day"]].append(s)
                for target in ("all_days","double_days"):
                    selected=[group for group in days.values() if len(group)==2 or target=="all_days"]
                    avg={k:mean(mean(t[k] for t in group) for group in selected)
                         for k in ("full","thin","igra")}
                    effects.append(dict(level=p,phase=phase,design=design,selection=target,
                                        flights=sum(map(len,selected)),days=len(selected),**avg))
    save(out,"phase_means",effects)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    a,z,out=map(Path,sys.argv[1:4])
    evaluate(stream(a),z,out)
