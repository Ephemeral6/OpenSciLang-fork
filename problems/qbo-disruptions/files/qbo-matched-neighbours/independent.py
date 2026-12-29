"""Separate raw-file path for pair/calendar checks. No analysis module imported."""
from collections import defaultdict
from math import cos,radians,log10
from pathlib import Path
from zipfile import ZipFile
import csv
import sys

import numpy as np


SG="SNM00048698"
P="RPM00098618"
T="MYM00096481"
PERIODS={"201911":30,"201912":31,"202001":31}


def cols(src):
    with src.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save(path,items):
    with path.open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)


def raw(directory,c):
    out={m:{} for m in PERIODS}
    with ZipFile(directory/(c+"-data.txt.zip")) as arc,arc.open(c+"-data.txt") as file:
        for line in file:
            assert line.startswith(b"#")
            tag=line[:36].split()
            assert tag[0]==("#"+c).encode() and len(tag)==7
            month=(tag[1]+tag[2]).decode()
            level={}
            use=(month in PERIODS and int(tag[4]) in (0,12))
            for _ in range(int(tag[6])):
                data=next(file)
                if not use or data[0] not in (49,50):
                    continue
                press=int(data[9:15])/100
                direction,speed=int(data[40:45]),int(data[46:51])
                if 30<=press<=50 and 0<=direction<=360 and speed>=0:
                    assert press not in level
                    level[press]=speed*.1*cos(radians(direction+90))
            if use:
                key=(tag[3]+tag[4]).decode()
                assert key not in out[month]
                t=int(tag[5])
                lag=None
                if t//100<24 and t%100<60:
                    mins=(t//100-int(tag[4]))*60+t%100
                    lag=min((mins,mins-1440,mins+1440),key=abs)
                out[month][key]=(level,lag)
    return out


def wind(profile,level,linear=False):
    left=[x for x in profile if x<=level]
    right=[x for x in profile if x>=level]
    if not left or not right:
        return None,None
    l,r=max(left),min(right)
    if l==r:
        return profile[l],0
    weight=(level-l)/(r-l) if linear else (log10(level)-log10(l))/(log10(r)-log10(l))
    return (1-weight)*profile[l]+weight*profile[r],r-l


def data_at(a,b,p,mode):
    obs={}
    for h in sorted(a.keys()&b.keys()):
        x,tx=a[h]
        y,ty=b[h]
        if mode!="available" and not all({30,50}<=set(z) for z in (x,y)):
            continue
        if mode=="interior" and min(len(x),len(y))<3:
            continue
        if mode in ("clocks","within90") and None in (tx,ty):
            continue
        if mode=="within90" and abs(tx-ty)>90:
            continue
        u,i=wind(x,p)
        v,j=wind(y,p)
        if u is None or v is None or mode=="tight5" and max(i,j)>5+1.e-8:
            continue
        obs[h]=(u,v)
    return obs


def check_value(series,m):
    d=defaultdict(list)
    for h,x in series.items():
        d[int(h[:2])].append(x)
    y={k:sum(v)/len(v) for k,v in d.items()}
    vals=[]
    for t in range(1,PERIODS[m]-3):
        # Total minus the removed observations, using day rather than launch weights.
        discard=[a for day,a in y.items() if day in range(t,t+5)]
        if len(discard)<len(y):
            vals.append((sum(y.values())-sum(discard))/(len(y)-len(discard)))
    return len(y),sum(y.values())/len(y),max(vals,default=None)


def inspect_pair(a,b,rows):
    errors=[]
    degrees=0
    for r in rows:
        month,p,mode=r["month"],int(r["hPa"]),r["sample"]
        v=data_at(a[month],b[month],p,mode)
        assert len(v)==int(r["common"])
        if not v:
            assert not r["sg_day"] and not r["site_day"]
            continue
        for i,k in enumerate(("sg","site")):
            cnt,x,top=check_value({h:vals[i] for h,vals in v.items()},month)
            assert cnt==int(r["days"])
            errors.append(abs(x-float(r[k+"_day"])))
            if top is not None:
                errors.append(abs(top-float(r[k+"_max_delete"])))
            degrees+=1
    return degrees,max(errors,default=0)


def calendar(rows,data):
    by=defaultdict(list)
    for a in rows:
        by[a["scope"],a["choice"],a["month"],a["hPa"]].append(a)
    errs=[]
    for (scope,i,m,level),group in by.items():
        slot=set.intersection(*({k for k,(v,_) in data[a["station"]][m].items() if {30,50}<=set(v)}
                                 for a in group))
        for a in group:
            assert len(slot)==int(a["slots"])
            obs={h:wind(data[a["station"]][m][h][0],int(level))[0] for h in slot}
            n,x,u=check_value(obs,m)
            assert n==int(a["days"])
            errs.extend([abs(x-float(a["day"])),abs(u-float(a["max_delete"]))])
    return max(errs)


def interval_check(a,b,m,claims):
    # Check all distinct pressure knots and supplied boundaries, using separate
    # profile construction and equal-day operators. Supplied boundaries are rounded.
    ordered=sorted(data_at(a,b,45,"primary"))
    days=sorted({h[:2] for h in ordered})
    if len(days)<10:
        assert not claims
        return 0
    knots=sorted({p for rawset in (a,b) for h in ordered for p in rawset[h][0]})
    extra={float(r[k]) for r in claims if int(r["count"]) for k in ["low","high"]}
    grid=sorted(set(knots)|extra|{40.,45.})
    profiles=[]
    for d in days:
        vs=[]
        for site in (a,b):
            block=[]
            for h in ordered:
                if h[:2]!=d:
                    continue
                y=site[h][0]
                p=sorted(y)
                block.append(np.interp(np.log10(grid),np.log10(p),[y[j] for j in p]))
            vs.append(np.mean(block,axis=0))
        profiles.append(vs)
    x=np.array(profiles)
    stack=[x.mean(axis=0)]
    for start in range(1,PERIODS[m]-3):
        kept=[not start<=int(day)<start+5 for day in days]
        stack.append(x[kept].mean(axis=0))
    count=0
    for rule,z in (("day",stack[0]),("omit",np.vstack(stack))):
        intervals=[(float(r["low"]),float(r["high"])) for r in claims
                   if r["rule"]==rule and int(r["count"])]
        assert any(r["rule"]==rule for r in claims)
        worst=z.max(axis=0)
        for p,value in zip(grid,worst):
            if abs(value)>1.e-7 and p not in (30,50):
                assert (value<0)==any(k<p<l for k,l in intervals)
            count+=1
        for lo,hi in intervals:
            for boundary in (lo,hi):
                if 30<boundary<50:
                    assert abs(worst[grid.index(boundary)])<1.e-6
    return count


def exceptions(data,plans):
    jan="202001"
    eligible=[]
    for s in (P,T):
        common=data_at(data[SG][jan],data[s][jan],45,"primary")
        chosen=dict(pair=list(common))
        if s==T:
            row=next(x for x in plans if x["scope"]=="month" and x["choice"]=="16" and
                     x["month"]==jan and x["hPa"]=="45")
            keys=row["time_keys"].split()
            assert set(keys)<=set(common)
            chosen["network"]=keys
            chosen["network_without_day31"]=[h for h in keys if h[:2]!="31"]
        else:
            chosen["pair_without_1_5"]=[h for h in common if int(h[:2])>5]
        for tag,slots in chosen.items():
            for level in (45,40):
                for label in (SG,s):
                    for linear in (False,True):
                        v={h:wind(data[label][jan][h][0],level,linear) for h in slots}
                        cnt,x,u=check_value({h:r[0] for h,r in v.items()},jan)
                        eligible.append(dict(pair=s,site=label,scope=tag,hPa=level,
                             method="pressure" if linear else "log",slots=len(slots),days=cnt,
                             wide=sum(q[1]>5+1.e-8 for q in v.values()),
                             endpoints_only=sum(q[1]==20 for q in v.values()),mean=x))
    return eligible


def run(folder,out,reference=None):
    data={}
    audit=[]
    rows=cols(out/"matched.csv")
    boundaries=cols(out/"pressure.csv")
    for loc in cols(out/"sites.csv"):
        station=loc["station"]
        data[station]=raw(reference if reference is not None and station==SG else folder,station)
        if station==SG:
            continue
        count,err=inspect_pair(data[SG],data[station],[r for r in rows if r["station"]==station])
        ticks=0
        for m in PERIODS:
            ticks+=interval_check(data[SG][m],data[station][m],m,
                         [r for r in boundaries if r["station"]==station and r["month"]==m])
        assert err<1.e-8
        audit.append(dict(station=station,nonempty_means=count,max_error=err,curve_checks=ticks))
        print(station,count,err,flush=True)
    cal=calendar(cols(out/"on_calendar.csv"),data)
    assert cal<1.e-8
    save(out/"audit.csv",audit)
    save(out/"cases.csv",exceptions(data,cols(out/"calendars.csv")))
    print("Largest discrepancies",max(q["max_error"] for q in audit),cal)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(*map(Path,sys.argv[1:]))
