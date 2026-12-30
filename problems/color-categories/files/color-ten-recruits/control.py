"""Literal splits on artificial matrices and direct prediction checks on WCS panels."""
from itertools import combinations
from math import comb
from pathlib import Path
import sys

import numpy as np
from rosters import solve,matrices,save,tasks,prepare,TOL

# Explicit per-mask training and test pair weights.
def states():
    t=np.array([(np.arange(1024)>>i)&1 for i in range(10)]).T
    cnt=t.sum(axis=1)
    masks=np.where((cnt>=2)&(cnt<=8))[0]
    x=t[masks]
    i,j=np.triu_indices(10,1)
    a=x[:,i]*x[:,j]
    b=(1-x[:,i])*(1-x[:,j])
    return masks,cnt[masks],a/a.sum(axis=1)[:,None],b/b.sum(axis=1)[:,None]


def check(exe,n,arr=None,models=None,cap=0):
    masks,sizes,r,s=states()
    if models:
        # Fold-specific, train-centered QR instead of the all-pairs raw least-squares fit.
        e,b,_,_=matrices(*models[0]);u,v,_,_=matrices(*models[1])
        arr=(e,u,b,v)
    ref=solve(exe,n,arr,cap)
    pair=list(combinations(range(n),2))
    used=0
    counts=np.zeros((7,4),dtype=np.int64)
    group=[]
    sums=np.zeros((7,2))
    slots=np.zeros(1024,dtype=bool)
    scaled=np.array([comb(10,k) for k in range(2,9)])
    for cohort in combinations(range(n),10):
        if cap and used==cap:
            break
        used+=1
        ix=[pair.index(p) for p in combinations(cohort,2)]
        if models:
            def gain(spec):
                Y,A,B,folds=spec
                target=Y[:,ix] @ s.T
                train=Y[:,ix] @ r.T
                errors=[]
                for X in (A,B):
                    score=np.zeros(len(masks))
                    for a1,b1 in folds:
                        scale=X[a1].std(axis=0)
                        assert np.min(scale)>0
                        Z=(X-X[a1].mean(axis=0))/scale
                        M=np.column_stack((np.ones(len(Z)),Z))
                        q0,r0=np.linalg.qr(M[a1],mode="reduced")
                        beta=np.linalg.solve(r0,q0.T @ train[a1])
                        pred=M[b1] @ beta
                        score+=((pred-target[b1])**2).sum(axis=0)
                    errors.append(score/len(Y))
                return errors[0]-errors[1]
            a,h=map(gain,models)
        else:
            A,H,B,V=(x[np.ix_(ix,ix)] for x in arr)
            a=((r @ A)*r).sum(1)-((r @ B)*s).sum(1)
            h=((r @ H)*r).sum(1)-((r @ V)*s).sum(1)
        good=(a>TOL)&(h>TOL)
        slots[masks]=good
        freq=[]
        for k in range(7):
            take=sizes==k+2
            keep=0
            for i in range(10):
                eligible=take & ((masks & (1<<i))>0)
                keep+=int((good[eligible] & slots[masks[eligible]^(1<<i)]).sum())
            g=int(good[take].sum())
            freq.append(g)
            counts[k]+=[int((a[take]>TOL).sum()),int((h[take]>TOL).sum()),g,keep]
            sums[k]+=[a[take].mean(),h[take].mean()]
        group.append(freq)
    assert used==ref[0]["sets"]
    matrix=np.array(group,dtype=np.int64)
    scores=matrix*(2520//scaled)
    assert np.all(2520%scaled==0)
    top=scores==scores.max(axis=1)[:,None]
    err=0
    for j,r0 in enumerate(ref):
        assert list(counts[j])==[r0[k] for k in ("edge","ring","both","kept")],(j,counts[j],r0)
        g=matrix[:,j]
        exp=dict(squares=g @ g, none=sum(g==0), all=sum(g==scaled[j]),
                 majority=sum(2*g>scaled[j]), best=sum(top[:,j]),
                 sole=sum(top[:,j] & (top.sum(axis=1)==1)))
        for k in (5,8):
            exp["beat"+str(k)]=sum(scores[:,j]>scores[:,k-2])
            exp["tie"+str(k)]=sum(scores[:,j]==scores[:,k-2])
        for key,x in exp.items():
            assert r0[key]==x,(j,key,x,r0[key])
        err=max(err,abs(sums[j,0]/used-r0["mean_edge"]),abs(sums[j,1]/used-r0["mean_ring"]))
    assert err<2e-13
    return dict(sets=used,splits=used*1002,both=int(counts[:,2].sum()),
                kept=int(counts[:,3].sum()),mean_error=err)


def trials(exe,raw,out):
    rng=np.random.default_rng(2251)
    case=[]
    for n in [10,11,12]:
        m=comb(n,2)
        z=np.zeros((m,m))
        o=z+1
        for mode,arr in [("both",(o,o,z,z)),("neither",(z,z,o,o)),("tie",(o,o,o,o)),
                         ("opposite",(o,z,z,o)),("random",tuple(rng.normal(size=(m,m)) for j in range(4)))]:
            entry=check(exe,n,arr=arr)
            case.append(dict(type=mode,n=n,id="",origin="",**entry))
    from fractions import Fraction
    m=45
    bonus=np.nextafter(0.,1.)
    for mode,a,b in [("exact",TOL,0.),("lower",np.nextafter(TOL,0.),0.),
                     ("higher",np.nextafter(TOL,1.),0.),("cancel",.25,.25-TOL),
                     ("tiny_loss",TOL,bonus),("tiny_win",TOL,-bonus)]:
        good=Fraction(float(a))-Fraction(float(b))>Fraction(TOL)
        A=np.full((m,m),a)
        B=np.full((m,m),b)
        rr=solve(exe,10,(A,A,B,B))
        for r in rr:
            assert r["near_edge"]==r["near_ring"]==r["splits"]
            assert r["both"]==r["edge"]==r["ring"]==good*r["splits"]
            assert r["kept"]==good*r["trials"]
        case.append(dict(type=mode,n=10,id="",origin="",sets=1,splits=1002,
                         both=sum(r["both"] for r in rr),kept=sum(r["kept"] for r in rr),mean_error=""))
    people,V=prepare(*raw)
    for start in [1,2,3,4]:
        for who,models in tasks(people,V,start):
            bound=0 if who.n<=12 else 3
            ans=check(exe,who.n,models=models,cap=bound)
            case.append(dict(type="QR",n=who.n,id=who.code,origin=start,**ans))
        print("all languages",start,len(case),flush=True)
    assert len(case)==21+4*79
    save(out,"controls",case)
    print(len(case),"controls",sum(r["splits"] for r in case),"splits")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    trials(sys.argv[4],[Path(t) for t in sys.argv[1:4]],Path(sys.argv[5]))
