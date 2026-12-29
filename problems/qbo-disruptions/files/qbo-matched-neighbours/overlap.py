"""Simultaneous observations and intersections of pressure bands at matched sites."""
from collections import Counter,defaultdict
from functools import reduce
from itertools import combinations
from math import comb
from pathlib import Path
import sys
from region import output,SG,MONTHS
from paired_sites import profiles,summary,regions,read

EVEN=int("01"*31,2)


def mask(d):
    return sum(1<<(2*(int(h[:2])-1)+int(h[2:])//12) for h,x in d.items() if x.complete)


def days(x):
    return ((x|(x>>1)) & EVEN).bit_count()


def labels(x):
    return [f"{1+j//2:02d}{12*(j%2):02d}" for j in range(62) if x&(1<<j)]


def joint(x,y):
    return tuple(a&b for a,b in zip(x,y))


def possible(v):
    return all(days(z)>=10 for z in v)


def search(masks):
    other=sorted(c for c in masks if c!=SG and possible(joint(masks[c],masks[SG])))
    best={}
    counts=Counter()
    def walk(start,subset,slots):
        counts[len(subset)]+=1
        if best and len(subset)>len(next(iter(best))):
            best.clear()
        if not best or len(subset)==len(next(iter(best))):
            best[subset]=slots
        for j in range(start,len(other)):
            shared=joint(slots,masks[other[j]])
            if possible(shared):
                walk(j+1,subset+(other[j],),shared)
    walk(0,(),masks[SG])
    assert len(best)==counts[max(counts)]
    return other,counts,best


def verify_sets(masks,other,best):
    # Flat enumeration at sizes k and k+1 using separate streams of time labels.
    k=len(next(iter(best)))
    codes={c:[(v&EVEN,(v>>1)&EVEN) for v in x] for c,x in masks.items()}
    def check(group):
        for t,(am,pm) in enumerate(codes[SG]):
            for name in group:
                a,b=codes[name][t]
                am &= a
                pm &= b
                if (am|pm).bit_count()<10:
                    return False
        return True
    assert {s for s in combinations(other,k) if check(s)}==set(best)
    assert not any(check(s) for s in combinations(other,k+1))


def band_rows(ident,sets):
    shared=[(30.,50.)]
    for other in sets:
        shared=[(max(a,c),min(b,d)) for a,b in shared for c,d in other if max(a,c)<min(b,d)]
    if not shared:
        return [dict(**ident,n=0,index=0,lo="",hi="",at40=0,at45=0)]
    return [dict(**ident,n=len(shared),index=i+1,lo=a,hi=b,at40=int(a<40<b),at45=int(a<45<b))
            for i,(a,b) in enumerate(shared)]


def pair_bands(table,bands):
    base=[r for r in table if r["sample"]=="primary" and r["hPa"]=="45" and r["qualified"]=="1"]
    fixed=set.intersection(*({r["station"] for r in base if r["month"]==m} for m in MONTHS))
    out=[]
    for m in MONTHS:
        for scope in ("all","inner","equatorial","balanced"):
            codes=sorted(r["station"] for r in base if r["month"]==m and
                         (scope=="all" or (scope=="balanced" and r["station"] in fixed)
                          or scope in ("inner","equatorial") and r[scope]=="1"))
            assert codes
            for rule in ("day","omit"):
                sets=[]
                for c in codes:
                    rows=[r for r in bands if (r["station"],r["month"],r["rule"])==(c,m,rule)]
                    assert rows
                    sets.append([(float(r["low"]),float(r["high"])) for r in rows if r["low"]])
                desc=dict(group=scope,month=m,rule=rule,sites=len(sets),some=sum(map(bool,sets)))
                out+=band_rows(desc,sets)
    return out


def main(cache,out):
    data={s["station"]:profiles(cache,s["station"]) for s in read(out/"sites.csv")}
    output(out,"intersection",pair_bands(read(out/"matched.csv"),read(out/"pressure.csv")))
    individual=[]
    paths=[]
    optimum=[]
    counts=[]
    for periods in [(t,) for t in MONTHS]+[MONTHS]:
        tag="month" if len(periods)==1 else "fixed"
        masks={s:tuple(mask(data[s][m]) for m in periods) for s in data}
        other,tally,best=search(masks)
        shared=reduce(joint,(masks[c] for c in other),masks[SG])
        for size in range(len(other)+1):
            counts.append(dict(scope=tag,period=periods[0] if tag=="month" else "three",
                               available=len(other),all_days=" ".join(str(days(s)) for s in shared),
                               size=size,total=comb(len(other),size),eligible=tally[size]))
        verify_sets(masks,other,best)
        print(tag,periods,max(tally),len(best),[days(s) for s in shared],flush=True)
        for idx,(subset,dates) in enumerate(sorted(best.items()),1):
            for month,clock in zip(periods,dates):
                ident=dict(scope=tag,choice=idx,month=month,others=len(subset),
                           days=days(clock),slots=clock.bit_count())
                ids=(SG,)+subset
                allowed=labels(clock)
                assert len({h[:2] for h in allowed})>=10
                narrowed={s:{h:data[s][month][h] for h in allowed} for s in ids}
                byrule=defaultdict(list)
                for c in ids:
                    pr=narrowed[c]
                    row=regions(pr,pr,month)
                    for rule in ("day","omit"):
                        byrule[rule].append([(v["low"],v["high"]) for v in row if v["rule"]==rule and v["count"]])
                for rule,sets in byrule.items():
                    paths+=band_rows(dict(**ident,rule=rule),sets)
                for p in (4500,4000):
                    points=[]
                    for c in ids:
                        z=summary(allowed,narrowed[c],p,month)
                        points.append(z)
                        individual.append(dict(**ident,station=c,hPa=p//100,**z))
                    peak=max(r["day"] for r in points)
                    worst=max(r["max_delete"] for r in points)
                    optimum.append(dict(**ident,hPa=p//100,sg_mean=points[0]["day"],
                                      nonnegative=sum(r["day"]>=0 for r in points),
                                      max_mean=peak,all_negative=int(peak<0),max_delete=worst,
                                      all_stable=int(max(peak,worst)<0),time_keys=" ".join(allowed)))
    for name,rows in (("sizes",counts),("calendars",optimum),("on_calendar",individual),
                      ("calendar_bands",paths)):
        output(out,name,rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*map(Path,sys.argv[1:3]))
