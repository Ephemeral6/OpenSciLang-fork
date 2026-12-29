"""Finite split frequencies for two paired prediction tasks on WCS responses."""
from pathlib import Path
import csv
from itertools import combinations
from math import comb,log,sqrt
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-training-sizes"))
from joint import (predicted,Board,prepare,sources,AREAS,save,designs,sectors,TOL)

DRAWS=65536
SEED=20261229
RADIUS=sqrt(log(2*3*79/.05)/(2*DRAWS))


def original(folder,key):
    with (folder/"languages.csv").open(encoding="utf-8") as f:
        data=list(csv.DictReader(f))
    assert len(data)==79
    return {int(t[key]):t for t in data}


def pairs(n,code):
    exact=n<=13
    if exact:
        indexes=range(n)
        groups=np.array([u+v for u in combinations(indexes,5)
                         for v in combinations([i for i in indexes if i not in u],5)])
        assert len(groups)==comb(n,5)*comb(n-5,5)
    else:
        rng=np.random.Generator(np.random.PCG64(SEED+code))
        groups=rng.permuted(np.broadcast_to(np.arange(n),(DRAWS,n)),axis=1)[:,:10]
        assert len(groups)==DRAWS
    assert np.min(np.diff(np.sort(groups,axis=1),axis=1))>=1
    ix=np.full((n,n),-1)
    i,j=np.triu_indices(n,1)
    ix[i,j]=ix[j,i]=np.arange(len(i))
    a,b=np.triu_indices(5,1)
    return exact,ix[groups[:,a],groups[:,b]],ix[groups[:,5+a],groups[:,5+b]]


def evaluate(Y,x,z,folds,tr,te):
    f=predicted(x,Y,folds)
    p=predicted(z,Y,folds)
    scale=len(Y)*100
    # For a split, sum the two matrices over train/train and train/test.
    a=((f-p).T @ (f+p))/scale
    b=(2*(f-p).T @ Y)/scale
    result=np.zeros(len(tr))
    for sl in range(0,len(tr),2048):
        u=tr[sl:sl+2048]
        v=te[sl:sl+2048]
        result[sl:sl+2048]=(a[u[:,:,None],u[:,None,:]]-b[u[:,:,None],v[:,None,:]]).sum(axis=(1,2))
    # Score two direct fits per fold on the first and last realized groups.
    errs=[]
    for k in (0,len(tr)-1):
        y=Y[:,tr[k]].mean(axis=1)
        target=Y[:,te[k]].mean(axis=1)
        scores=[]
        for X in [x,z]:
            sse=0.
            for fit,test in folds:
                center=X[fit].mean(axis=0)
                st=X[fit].std(axis=0)
                A=(X-center)/st
                intercept=y[fit].mean()
                beta=np.linalg.pinv(A[fit]) @ (y[fit]-intercept)
                r=target[test]-intercept-A[test] @ beta
                sse+=r @ r
            scores.append(sse/len(Y))
        errs.append(abs(scores[0]-scores[1]-result[k]))
    assert max(errs)<1.e-13
    return result,max(errs)


def bounds(p,r):
    return max(0.,p-r),min(1.,p+r)


def run(raw,edge,ring,out):
    ref=[original(edge,"id"),original(ring,"code")]
    people,V=prepare(*raw)
    board=Board()
    entries=[]
    audit=[]
    for g in AREAS:
        src=sources(people,g)
        ed=designs(V,src)
        u,v=board.design(board.inputs(V,src))
        spec=[("edge",ed["base"],ed["plus"],list(sectors())),
              ("ring",u,v,board.blocks())]
        for who in [p for p in people if p.area==g]:
            k=who.code
            n=who.n
            exact,tr,te=pairs(n,k)
            gains=[]
            key=dict(id=k,language=who.name,area=g,n=n,exact=int(exact),draws=len(tr))
            for (label,x,z,folds),Y,prior in zip(spec,(who.B,board.W @ who.B),ref):
                scores,err=evaluate(Y,x,z,folds,tr,te)
                avg=scores.mean()
                assert prior[k]["language"]==who.name
                truth=float(prior[k]["gain"])
                spread=scores.std(ddof=1)
                se=spread/sqrt(len(scores))
                assert abs(avg-truth)<(1.e-13 if exact else 7*se)
                audit.append(dict(**key,task=label,expected=truth,estimated=avg,sd=spread,
                                  mc_se=0 if exact else se,abs_error=abs(avg-truth),
                                  abs_z=0 if exact else abs(avg-truth)/se,direct=err,
                                  ties=int((abs(scores)<=TOL).sum()),closest=min(abs(scores))))
                gains.append(scores)
            a,b=gains
            e=a>TOL
            u=b>TOL
            both=e&u
            pe,pu,p=e.mean(),u.mean(),both.mean()
            r=0 if exact else RADIUS
            l,h=bounds(p,r)
            le,he=bounds(pe,r)
            lu,hu=bounds(pu,r)
            de,du=(float(x[k]["gain"]) for x in ref)
            entries.append(dict(**key,edge=int(e.sum()),ring=int(u.sum()),both=int(both.sum()),
                                neither=int((~(e|u)).sum()),p_edge=pe,p_ring=pu,p_both=p,
                                lower=l,upper=h,product=pe*pu,excess=p-pe*pu,
                                excess_low=l-he*hu,excess_high=h-le*lu,
                                mean_signs=("+" if de>TOL else "-")+("+" if du>TOL else "-")))
        print(g,len(entries),flush=True)
    save(out,"splits",entries)
    save(out,"audit",audit)
    print("exact",sum(t["exact"] for t in entries),"draws",sum(t["draws"] for t in entries),
          "band",RADIUS,"z",max(t["abs_z"] for t in audit),"ties",sum(t["ties"] for t in audit))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run([Path(p) for p in sys.argv[1:4]],*[Path(p) for p in sys.argv[4:7]])
