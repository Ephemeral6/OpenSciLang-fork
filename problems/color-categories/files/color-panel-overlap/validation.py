"""Compare overlap tables to all ordered pairs for six small WCS languages."""
from pathlib import Path
from itertools import combinations
from math import comb
import sys
import numpy as np
from sweep import moments,layout,prepare,Board,sources,designs,sectors,TOL
from transitions import invert,write,read
from inputs import NAMES,LEFT,RIGHT,responses


def support(n,k):
    sets=np.array(list(combinations(range(n),k)),dtype=np.int64)
    masks=np.array([sum(1<<i for i in g) for g in sets])
    r,s=np.where((masks[:,None]&masks[None,:])==0)
    assert len(r)==comb(n,k)*comb(n-k,k)
    return sets,r,s


def classify(n,k,labels):
    # For an anchor in lex order, compatible panels in lex order are the
    # same lex ordering on the n-k remaining positions, so overlaps repeat.
    choices=list(combinations(range(n-k),k))
    size=len(choices)
    idx=16*np.array([[len(set(t)&set(v)) for t in choices] for v in choices])
    tally=np.zeros((k+1)*16,dtype=np.int64)
    for row in labels.reshape((-1,size)):
        z=idx+4*row[:,None]+row[None,:]
        tally+=np.bincount(z.ravel(),minlength=len(tally))
    assert tally.sum()==comb(n,k)*size**2
    return tally.reshape((k+1,4,4))


def check(data,table):
    assert len(data)>0
    assert sum(int(v["total"]) for v in data)==int(table.sum())
    for v in data:
        j=int(v["j"])
        for a in range(4):
            for b in range(4):
                assert int(v[f"t{a}{b}"])==int(table[j,a,b])


def toys():
    tests=[]
    rng=np.random.default_rng(20261230)
    for n in [10,11,12,13,14,15]:
        k=5
        sets,tr,te=support(n,k)
        m=len(sets)
        colex,_=layout(n)
        labels={tuple(row):j for j,row in enumerate(colex)}
        ids=np.array([labels[tuple(row)] for row in sets])
        rev=np.lexsort((tr,te))
        for trial in ("member","random","opposite"):
            x=sets[te,0]==0
            y=x if trial=="member" else ~x
            if trial=="random":
                x=rng.random(len(tr))<.42
                y=rng.random(len(tr))<.55
            flags=x.astype(np.uint8)+2*y.astype(np.uint8)
            arr=np.zeros((m,m),dtype=np.uint8)
            arr[ids[tr],ids[te]]=flags
            packed=np.zeros((m,(m+3)//4),dtype=np.uint8)
            for j in range(4):
                z=arr[:,j::4]
                packed[:,:z.shape[1]]+=z<<(2*j)
            total=(int(x.sum()),int(y.sum()),int((x&y).sum()))
            for fixed,ans in moments(n,packed):
                t=invert(n,k,total,ans)
                truth=classify(n,k,flags if fixed=="train" else flags[rev])
                check(t,truth)
                if trial!="random":
                    for v in t:
                        h=v["j"] if fixed=="train" else k
                        expected=h if trial=="member" else k-h
                        assert v["cross"]*n==v["total"]*expected
                tests.append(dict(n=n,example=trial,fixed=fixed,counts=len(t)*16,
                                  ordered_pairs=int(truth.sum())))
    return tests


def wcs(archive,lab,places,out,case):
    origin=int(case=="start2")
    ref={}
    for r in read(out/"counts.csv"):
        if r["case"]==case:
            ref.setdefault(int(r["id"]),{}).setdefault(r["fixed"],[]).append(r)
    pop,V=prepare(archive,lab,places)
    b=Board()
    checks=[]
    for code,name,terms in responses(archive):
        n=len(terms[NAMES[0]])
        if n<11 or (n>13 and name!="Amuzgo"):
            continue
        if code not in ref:
            continue
        row=next(p for p in pop if p.code==code)
        sets,tr,te=support(n,5)
        A=np.array([terms[t] for t in NAMES])
        vocab=np.unique(A)
        Y=np.empty((600,len(sets)))
        for col,g in enumerate(sets):
            y=A[:,g]
            hist=np.column_stack([(y==t).sum(axis=1) for t in vocab])
            delta=hist[LEFT]-hist[RIGHT]
            changes=(y[LEFT]!=y[RIGHT]).sum(axis=1)
            Y[:,col]=((delta*delta).sum(axis=1)-2*changes)/40
        H=Y[:320].reshape(8,40,-1)
        Vt=Y[320:].reshape(7,40,-1)
        def perimeter(i,j):
            p,q=(j+1)%40,(j+2)%40
            return (-H[i,j]+H[i,p]-Vt[i,q]+Vt[i+1,q]-H[i+2,p]+H[i+2,j]-Vt[i+1,j]+Vt[i,j])/8
        W=np.array([perimeter(i,j) for i in range(6) for j in range(40)])
        src=sources(pop,row.area)
        edge=designs(V,src)
        tasks=[(Y,(edge["base"],edge["plus"]),list(sectors(start=origin))),
               (W,b.design(b.inputs(V,src)),b.blocks(start=origin))]
        results=[]
        for x,features,folds in tasks:
            scores=[]
            for X in features:
                guess=np.zeros_like(x)
                for fit,test in folds:
                    Z=(X-X[fit].mean(axis=0))/X[fit].std(axis=0)
                    Z=np.column_stack((np.ones(len(Z)),Z))
                    q,u=np.linalg.qr(Z[fit],mode="reduced")
                    guess[test]=Z[test] @ np.linalg.solve(u,q.T @ x[fit])
                values=np.empty(len(tr))
                for k in range(0,len(tr),1024):
                    j=slice(k,k+1024)
                    delta=guess[:,tr[j]]-x[:,te[j]]
                    values[j]=np.mean(delta*delta,axis=0)
                scores.append(values)
            results.append(scores[0]-scores[1]>TOL)
        e,u=results
        flags=e.astype(np.int64)+2*u.astype(np.int64)
        rev=np.lexsort((tr,te))
        for mode,order in [("train",flags),("test",flags[rev])]:
            truth=classify(n,5,order)
            check(ref[code][mode],truth)
            checks.append(dict(case=case,id=code,language=name,n=n,fixed=mode,
                               splits=len(tr),counts=len(ref[code][mode])*16,
                               ordered_pairs=int(truth.sum())))
    assert len(checks)==12
    return checks


def run(archive,lab,places,out,cases):
    tests=toys()
    print("synthetic",len(tests),sum(t["counts"] for t in tests),flush=True)
    write(out/"controls.csv",tests)
    results=[]
    for case in cases:
        group=wcs(archive,lab,places,out,case)
        print(case,sum(t["ordered_pairs"] for t in group),sum(t["counts"] for t in group),flush=True)
        results.extend(group)
    write(out/"direct.csv",results)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(*[Path(x) for x in sys.argv[1:5]],sys.argv[5:] or ["primary","start2"])
