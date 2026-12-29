"""Match repeated chips and compute exact sensitivity checks."""
from collections import Counter
import sys
from pathlib import Path
from fractions import Fraction as F

from neighbors import read,save,checks,combine


def run(src,out):
    checks()
    out.mkdir(exist_ok=True,parents=True)
    keys,coords,distance,rank,data,report=read(src)
    save(out,"groups",report)
    scans=[]
    for name,k,options in [("primary",10,{"one":True}),("k5",5,{}),("k20",20,{}),
                           ("k40",40,{}),("all",599,{}),("mutual",10,{"mutual":True}),
                           ("exact2",10,{"exact":True}),("id_weight",10,{"by_id":True})]:
        summary,agg,edges,res=combine(data,rank,distance,name,k,**options)
        scans.append(summary)
        print(name,summary["edges"],summary["ids"],summary["fraction"],flush=True)
        if name=="primary":
            core=edges
            points=res
            values=agg
    save(out,"conditions",scans)
    save(out,"exact",[dict(quantity=k,value=str(x),decimal=float(x)) for k,x in values.items()])
    pool=[]
    for item in points.values():
        a,b=item["within"],item["across"]
        pool.append(("equal" if a==b else "more" if a>b else "less",
                     "both" if min(a,b)>0 else "within" if a>0 else "across" if b>0 else "none"))
    save(out,"directions",[dict(within_vs_across=k[0],present=k[1],edges=n)
                           for k,n in sorted(Counter(pool).items())])
    results=[]
    for label in ("id","chip"):
        items=(sorted(set(u for ids in core.values() for u in ids)) if label=="id"
               else sorted(set(i for e in core for i in e)))
        vals=[]
        counts=[]
        for key in items:
            kw=dict(exclude=key) if label=="id" else dict(except_chip=key)
            s,_,_,_=combine(data,rank,distance,label,10,**kw)
            vals.append(F(s["fraction_exact"]))
            counts.append(s["edges"])
        results.append(dict(mode=label,removals=len(items),min_edges=min(counts),max_edges=max(counts),
                            minimum=float(min(vals)),maximum=float(max(vals)),
                            below=sum(f<F(1,2) for f in vals),equal=sum(f==F(1,2) for f in vals),
                            above=sum(f>F(1,2) for f in vals)))
        print(results[-1],flush=True)
    # Single edge deletions use unchanged rank and ID availability.
    u=values["within"]*len(core)
    v=values["total"]*len(core)
    vals=[(u-s["within"])/(v-s["total"]) for s in points.values()]
    results.append(dict(mode="edge",removals=len(vals),min_edges=len(vals)-1,max_edges=len(vals)-1,
                        minimum=float(min(vals)),maximum=float(max(vals)),
                        below=sum(f<F(1,2) for f in vals),equal=sum(f==F(1,2) for f in vals),
                        above=sum(f>F(1,2) for f in vals)))
    save(out,"deletions",results)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
