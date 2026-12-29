"""Exploratory worst-case response to changing hours and deleting observed days."""
from collections import defaultdict
from itertools import product, combinations
from math import exp, log
from pathlib import Path
from statistics import fmean
import sys
import numpy as np

from sampling import load,save,MONTHS,FIELDS,profile_set,pool
from bands import complete,values,winds,reduced


def joint_bound(table,days,k):
    # Extreme within-day weights; select the D-k largest of the resulting D values.
    groups=defaultdict(list)
    for i,d in enumerate(days):
        groups[d].append(i)
    assert 0<=k<len(groups)
    v=np.array([np.max(table[idx],axis=0) for idx in groups.values()])
    return np.mean(np.sort(v,axis=0)[k:],axis=0)


def upper_series(table,days,k):
    return np.max(joint_bound(table,days,k),axis=0)


def support_interval(p,y,days,k):
    # y dimensions: launch, source, knot. Between adjacent knots the maximum
    # over deterministic selectors is convex in log pressure. Bracket from
    # the 45 hPa knot; this function does not enumerate other components.
    b=upper_series(y,days,k)
    mid=p.index(4500)
    if b[mid]>=0:
        return float(b[mid]),None
    def find(direction):
        i=mid
        while 0<=i+direction<len(p) and b[i+direction]<0:
            i+=direction
        if not 0<=i+direction<len(p):
            return (p[i]/100,1)
        j=i+direction
        # At a convex function's sublevel boundary, bisect a negative/nonnegative pair.
        u,v=0.,1.
        for _ in range(43):
            t=(u+v)/2
            z=(1-t)*y[:,:,i]+t*y[:,:,j]
            if upper_series(z,days,k)<0:
                u=t
            else:
                v=t
        assert abs(v-u)<1e-12
        return p[i]*exp(((u+v)/2)*log(p[j]/p[i]))/100,0
    return float(b[mid]),(*find(-1),*find(1))


def controls():
    rng=np.random.default_rng(712)
    tested=0
    for n in range(2,8):
        data=[rng.normal(size=1+(i%2)) for i in range(n)]
        y=np.concatenate(data)
        idx=[i for i,a in enumerate(data) for _ in a]
        for k in range(n//2+1):
            # Exhaust *all* deletions up to k and *all* choices of retained hours.
            by_force=max(fmean(z) for dropped in range(k+1)
                         for keep in combinations(range(n),n-dropped)
                         for z in product(*(data[j] for j in keep)))
            assert abs(joint_bound(y,idx,k)-by_force)<1e-14
            tested+=1
    p=[3000,4500,5000]
    y=np.array([[[1.,-1.,-3.]], [[-2.,-1.,3.]]])
    b,edges=support_interval(p,y,[1,1],0)
    assert b==-1 and abs(edges[0]-np.sqrt(30*45))<1e-11
    assert abs(edges[2]-45*(50/45)**.25)<1e-11
    assert support_interval(p,-y,[1,1],0)[1] is None
    print("brute-force bounds",tested,"and two interval controls OK")


def run(cache,out,months):
    controls()
    bounds=[]
    curves=[]
    bands=[]
    for m in months:
        rec,_=load(cache,m)
        for level in (4500,4000):
            allrows,_=profile_set(rec,level)
            keep={t:v for t,v in allrows.items() if "endpoints" in v}
            days=pool(keep)
            for field in FIELDS:
                order=[]
                for day,ids in days.items():
                    s=max(ids,key=lambda t:keep[t][field])
                    order.append((keep[s][field],day,s.hour))
                order.sort()
                n=len(days)
                for k in range(n//2+1):
                    average=fmean(x[0] for x in order[k:])
                    bounds.append(dict(month=m,level=level//100,field=field,
                        days=n,drop=k,maximum=average,
                        excluded=" ".join(str(day) for _,day,_ in order[:k])))
        profiles={}
        for t,(h,l,info) in rec.items():
            h,l=winds(h or []),winds(l)
            if complete(h,l):
                profiles[t]=(h,reduced(h,l),l)
        p=sorted({3000,4000,4500,5000}|{x for f in profiles.values() for prof in f
                                       for x in prof if 3000<=x<=5000})
        y=np.array([[values(pr,p) for pr in f] for f in profiles.values()])
        days=[t.day for t in profiles]
        for k in (0,1,5):
            maximum,ans=support_interval(p,y,days,k)
            row=dict(month=m,flights=len(days),days=len(set(days)),drop=k,max45=maximum,
                     lo="",lo_closed="",hi="",hi_closed="")
            if ans:
                row.update(zip(("lo","lo_closed","hi","hi_closed"),ans))
            bands.append(row)
            w=joint_bound(y,days,k)
            for j,t in enumerate(p):
                curves.append(dict(month=m,hPa=t/100,drop=k,**dict(zip(FIELDS,w[:,j]))))
    save(out,"adversarial",bounds)
    save(out,"worst_knots",curves)
    save(out,"worst45",bands)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or MONTHS)
