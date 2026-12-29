"""Can one reweight three other regions without making any language worse?"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys
import numpy as np
from cone import (checks,dot,weights,normal,positive,average,gain,apply,
                  best_count,witness,optimum)

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"color-perimeter"))
from frame import Board,prepare,save,AREAS
from inputs import screen,incident


@dataclass
class Panel:
    code:int
    name:str
    area:str
    n:int
    field:list
    noise:F
    s5:F


def panel(person,B):
    # Exact pair sums. Each entry before scaling is an integer times 1/16.
    x=(B*16).astype(np.int64)
    assert np.array_equal(x,B*16) and abs(x).max()<=16
    n=person.n
    r=comb(n,2)
    m=len(x)
    h=incident(n).astype(np.int64)
    values=x.sum(axis=1)
    s=int(values@values)
    p=int((x*x).sum())
    y=x@h
    one=int((y*y).sum())-2*p
    zero=s-p-one
    # These intermediate integer products fit in int64 for the WCS screen.
    assert n<=25 and m<=240 and (16*r)**2*m<2**40
    norm=r*m*256
    q2=F(p,norm)
    q1=F(one,norm*2*(n-2))
    q0=F(zero,norm*comb(n-2,2))
    s5=(3*q0+6*q1+q2)/10
    noise=F(s,norm*r)-q0
    return Panel(person.code,person.name,person.area,n,[F(int(v),r*16) for v in values],
                 noise,s5)


def mean_field(samples):
    return [sum(t,F(0))/len(t) for t in zip(*(s.field for s in samples))]


def sub(x,y):
    return [a-b for a,b in zip(x,y)]


def ip(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))/len(x)


def relative(values):
    return tuple(v/sum(values) for v in values)


def fit(rows,target,region_fields):
    labels=[g for g in AREAS if g!=target]
    chunks=[[r for r in rows if r.area==g] for g in labels]
    # These two non-oracle choices are computed before accessing the target.
    equal_language=relative([F(len(c)) for c in chunks])
    uncertainty=[sum(s.noise for s in c)/(len(c)**2) for c in chunks]
    inverse=relative([1/u for u in uncertainty]) if min(uncertainty)>0 else (F(1,3),)*3
    z=[region_fields[g] for g in labels]
    mu=[(a+b+c)/3 for a,b,c in zip(*z)]
    a,b=sub(z[0],z[2]),sub(z[1],z[2])
    H=(ip(a,a),ip(a,b),ip(b,b))
    assert positive(H)
    outcomes=[r for r in rows if r.area==target]
    res=[sub(r.field,mu) for r in outcomes]
    V=[(ip(a,t),ip(b,t)) for t in res]
    zero=ip(mu,mu)
    base=[s.s5+zero-2*ip(s.field,mu) for s in outcomes]
    cert=witness(V)
    answer=best_count(H,V)
    assert answer is not None
    count,step,nrays=answer
    assert (count==len(V))==(cert is None)
    if cert is not None:
        assert sum(cert.values())==1 and min(cert.values())>0
        assert all(sum(t*V[i][j] for i,t in cert.items())==0 for j in range(2))
    best=optimum(H,average(V))
    # First-order inequality at each simplex vertex proves global optimality.
    u,v=average(V)
    aa,bb=apply(H,best)
    for w in ((1,0,0),(0,1,0),(0,0,1)):
        p,q=normal(w)
        assert dot((u-aa,v-bb),(p-best[0],q-best[1]))<=0
    moves=dict(languages=normal(equal_language),precision=normal(inverse),
               fewest=step,mean=best)
    return labels,outcomes,H,V,base,moves,cert,count,nrays,uncertainty


def analyze(pop,name,summary,strategy,certs,entries):
    centers={g:mean_field([p for p in pop if p.area==g]) for g in AREAS}
    for g in AREAS:
        labels,items,H,V,base,moves,cert,count,nrays,unc=fit(pop,g,centers)
        key=dict(domain=name,region=g)
        N=len(V)
        summary.append(dict(**key,languages=N,donors="/".join(labels),rays=nrays,
                            min_worse=N-count,all_better=cert is None,base=float(sum(base)/N),
                            h11=str(H[0]),h12=str(H[1]),h22=str(H[2]),
                            det=str(H[0]*H[2]-H[1]**2),
                            var1=float(unc[0]),var2=float(unc[1]),var3=float(unc[2])))
        for i,weight in (cert or {}).items():
            certs.append(dict(**key,code=items[i].code,language=items[i].name,
                              coefficient=str(weight),decimal=float(weight)))
        per=[]
        for r,v,z in zip(items,V,base):
            per.append(dict(**key,code=r.code,language=r.name,n=r.n,
                            v1=str(v[0]),v2=str(v[1]),base=float(z)))
        for label,d in moves.items():
            vals=[gain(H,v,d) for v in V]
            x,y,t=weights(d)
            assert min(x,y,t)>=0 and x+y+t==1
            worse=sum(q<0 for q in vals)
            if sum(vals)>0:
                assert worse>=N-count
            if label=="fewest":
                assert worse==N-count and sum(vals)>0
            strategy.append(dict(**key,rule=label,n=N,donors="/".join(labels),
                                 first=str(x),second=str(y),third=str(t),
                                 w1=float(x),w2=float(y),w3=float(t),
                                 gain=float(sum(vals)/N),relative=float(sum(vals)/sum(base)),
                                 better=sum(q>0 for q in vals),worse=worse,
                                 worst=float(min(vals)),best=float(max(vals))))
            for r,val in zip(per,vals):
                r[label]=float(val)
        entries.extend(per)
        print(name,g,"minimum worse",N-count,"of",N,"cert",len(cert or {}),
              "gains",[(q["rule"],round(q["gain"]*1e6,4),q["worse"]) for q in strategy[-4:]],flush=True)


def run(files,out):
    checks()
    people,V=prepare(*files)
    board=Board()
    tables=[board.items(p).B for p in people]
    admitted={p.code for p in screen(people)}
    summary,strategy,certs,entries=[],[],[],[]
    for name,mask in (("all",board.row>=0),("middle",(board.row>0)&(board.row<5)),
                      ("light",board.row==0),("dark",board.row==5)):
        pop=[panel(p,B[mask]) for p,B in zip(people,tables)]
        analyze(pop,name,summary,strategy,certs,entries)
        if name=="all":
            analyze([t for t in pop if t.code in admitted],"screen",summary,strategy,certs,entries)
    for label,rows in [("regions",summary),("strategy",strategy),
                       ("certificates",certs),("languages",entries)]:
        save(out,label,rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    run([Path(q) for q in sys.argv[1:4]],Path(sys.argv[4]))
