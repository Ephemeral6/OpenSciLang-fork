"""Continuous pressure intervals where every predeclared profile average is negative."""
from math import exp,log,isclose
from pathlib import Path
import sys

import numpy as np
from sampling import MONTHS,FIELDS,P0,P1,load,winds,estimate,save,slots,weights,at,reduced


def complete(high,low):
    if not {P0,P1}.issubset(low):
        return False
    bends=sorted({P0,P1}|{x for x in high if P0<=x<=P1})
    if any(estimate(high,p) is None for p in (P0,P1)):
        return False
    return all(estimate(high,(a+b)/2) is not None for a,b in zip(bends,bends[1:]))


def values(profile,p):
    ps=sorted(profile)
    assert ps[0]<=p[0] and ps[-1]>=p[-1]
    return np.interp(np.log(p),np.log(ps),[profile[u] for u in ps])


def regions(p,arr,names):
    # arr[k] is affine in log pressure between adjacent knots.
    assert arr.shape==(len(names),len(p)) and np.isfinite(arr).all()
    assert np.all(np.diff(p)>0) and p[0]>0
    spans=[]
    good=np.max(arr,axis=0)<0
    for j in range(len(p)-1):
        a,b=arr[:,j],arr[:,j+1]
        if np.any((a>=0)&(b>=0)):
            continue
        left,right=0.,1.
        start,stop="edge","edge"
        if np.any(a>=0):
            idx=np.flatnonzero(a>=0)
            roots=a[idx]/(a[idx]-b[idx])
            m=int(np.argmax(roots))
            left=float(roots[m])
            start=names[idx[m]]
        if np.any(b>=0):
            idx=np.flatnonzero(b>=0)
            roots=-a[idx]/(b[idx]-a[idx])
            m=int(np.argmin(roots))
            right=float(roots[m])
            stop=names[idx[m]]
        if left>=right:
            continue
        def pos(z):
            if z==0:
                return p[j]
            if z==1:
                return p[j+1]
            return p[j]*exp(z*log(p[j+1]/p[j]))
        lo,hi=pos(left),pos(right)
        assert np.max(a+(b-a)*((left+right)/2))<0
        if spans and spans[-1]["end"]==j and good[j]:
            spans[-1].update(upper=hi,lim_hi=stop,hi_closed=int(good[j+1]),end=j+1)
        else:
            spans.append(dict(lower=lo,upper=hi,lo_closed=int(good[j]),
                              hi_closed=int(good[j+1]),lim_lo=start,lim_hi=stop,end=j+1))
    for span in spans:
        span.pop("end")
    return spans


def included(x,s):
    return ((x>s["lower"] or x==s["lower"] and s["lo_closed"])
            and (x<s["upper"] or x==s["upper"] and s["hi_closed"]))


def test():
    # Endpoints of the maximum are positive, yet an interior interval is negative.
    p=[25.,400.]
    ans=regions(p,np.array([[-3.,1.],[1.,-3.]]),["dec1","dec2"])
    assert len(ans)==1 and isclose(ans[0]["lower"],50.) and isclose(ans[0]["upper"],200.)
    assert not ans[0]["lo_closed"] and not ans[0]["hi_closed"]
    assert not regions(p,np.array([[-1.,1.],[1.,-1.]]),["a","b"])
    ans=regions([1.,2.,3.],np.array([[-1.,0.,-1.]]),["a"])
    assert len(ans)==2 and not any(included(2.,s) for s in ans)
    ans=regions([1.,2.,3.],np.array([[-1.,-1.,-1.]]),["a"])
    assert len(ans)==1 and all(included(x,ans[0]) for x in [1.,2.4,3.])
    assert complete({3000+100*i:0 for i in range(21)},{3000:1,5000:1})
    assert not complete({3000:0,5000:0},{3000:1,5000:1})


def panel(rec,m):
    d={}
    dropped=[]
    for t,(x,y,info) in rec.items():
        h,l=winds(x or []),winds(y)
        if complete(h,l):
            d[t]=h,reduced(h,l),l
        elif {P0,P1}.issubset(l):
            dropped.append((t.day,t.hour,min(h,default=None),max(h,default=None)))
    print(m,"missing full range",dropped)
    points=sorted({P0,P1,4000,4500}|{p for three in d.values() for pr in three
                                    for p in pr if P0<=p<=P1})
    ids=sorted(d)
    Y=np.array([[values(prof,points) for prof in d[t]] for t in ids])
    for t,z in zip(ids,Y):
        h,b,l=d[t]
        for p in [4000,4500]:
            expected=at(h,l,b,p)
            assert all(abs(expected[key]-z[j,points.index(p)])<1.e-9 for j,key in enumerate(FIELDS))
    labels,w=weights(ids,len(slots(m))//2)
    out=np.einsum("ij,jkl->kil",w,Y)
    return points,out,[r[0] for r in labels],ids


def main(cache,out,months=MONTHS):
    test()
    groups=[]
    extrema=[]
    for m in months:
        rec,_=load(cache,m)
        pts,x,rules,ids=panel(rec,m)
        n=len(pts)
        # Test interval membership against the 0.1 hPa grid (in Pa).
        fine=np.arange(3000,5001,10)
        for source in ("joint",)+FIELDS:
            for setting in ("day","base5","full"):
                k={"day":1,"base5":5,"full":len(rules)}[setting]
                indices=range(len(FIELDS)) if source=="joint" else [FIELDS.index(source)]
                matrix=np.concatenate([x[i,:k] for i in indices])
                names=[FIELDS[i]+"_"+label for i in indices for label in rules[:k]]
                header=dict(month=m,source=source,group=setting,flights=len(ids),
                            days=len({t.day for t in ids}),knots=n,curves=len(names))
                spans=regions(pts,matrix,names)
                tab=np.array([np.interp(np.log(fine),np.log(pts),row) for row in matrix])
                flags=np.max(tab,axis=0)<0
                assert all(bool(v)==any(included(p,u) for u in spans) for v,p in zip(flags,fine))
                if source=="joint":
                    print(m,setting,len(ids),len(names),[(round(u["lower"]/100,4),round(u["upper"]/100,4)) for u in spans])
                if not spans:
                    groups.append(dict(**header,count=0,low="",high="",lo_closed="",hi_closed="",
                                       low_limiter="",high_limiter="",at45=0,at40=0))
                for s in spans:
                    groups.append(dict(**header,count=len(spans),low=s["lower"]/100,high=s["upper"]/100,
                                       lo_closed=s["lo_closed"],hi_closed=s["hi_closed"],
                                       low_limiter=s["lim_lo"],high_limiter=s["lim_hi"],
                                       at45=int(included(4500,s)),at40=int(included(4000,s))))
                if source=="joint":
                    for j,p in enumerate(pts):
                        col=matrix[:,j]
                        extrema.append(dict(month=m,sample=setting,hPa=p/100,lower=min(col),
                                            upper=max(col),limiter=names[int(np.argmax(col))]))
    save(out,"bands",groups)
    save(out,"envelopes",extrema)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or MONTHS)
