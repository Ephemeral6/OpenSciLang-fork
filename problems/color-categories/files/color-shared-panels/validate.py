"""Independent checks on synthetic incidence tables and on six small WCS languages."""
from itertools import combinations
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr
from aggregate import save,unpack
from collect import Board,prepare,sources,sectors,designs,pack,layout,TOL
from inputs import NAMES,LEFT,RIGHT,responses
from decomposition import projection,eigenvalues


def support(n,k):
    sets=np.array(list(combinations(range(n),k)),dtype=np.int64)
    masks=np.array([sum(1<<i for i in g) for g in sets])
    r,s=np.where((masks[:,None]&masks[None,:])==0)
    assert len(r)==comb(n,k)*comb(n-k,k)
    return sets,r,s


def explicit(size,r,s,e,u):
    # Direct least squares on two one-hot panels. Includes the constant implicitly.
    d=len(r)
    A=coo_matrix((np.ones(2*d),(np.tile(np.arange(d),2),np.r_[r,s+size])),
                 shape=(d,2*size)).tocsr()
    b=1.*e-e.mean()
    c=1.*u-u.mean()
    if d<=4000:
        g=A.toarray()
        z=g @ np.linalg.lstsq(g,np.column_stack((b,c)),rcond=None)[0]
        x,y=z.T
    else:
        def fitted(w):
            solution=lsqr(A,w,atol=1e-14,btol=1e-14,iter_lim=100)
            return A @ solution[0]
        x,y=fitted(b),fitted(c)
    def inner(a,t):
        return np.mean(a*t)
    def conditional(key):
        freq=np.bincount(key)
        return inner(np.bincount(key,weights=b)/freq,np.bincount(key,weights=c)/freq)
    return dict(cov=inner(b,c),train=conditional(r),test=conditional(s),
                projected=inner(x,y),residual=inner(b-x,c-y),
                res_var_edge=inner(b-x,b-x),res_var_ring=inner(c-y,c-y))


def incident(size,r,s,e,u):
    return np.column_stack([np.bincount(key[flag],minlength=size)
                            for key in (r,s) for flag in (e,u)])


def synthetic(out):
    tests=[]
    rng=np.random.default_rng(20261229)
    for n,k in [(4,1),(5,2),(6,2),(7,3),(8,2),(9,3),(10,5)]:
        sets,r,s=support(n,k)
        m=len(sets)
        other,rank=layout(n,k)
        lookup={tuple(t):j for j,t in enumerate(sets)}
        order=[lookup[tuple(t)] for t in other]
        assert len(set(order))==m
        intersections=np.array([[len(set(a)&set(b)) for b in sets] for a in sets])
        M=[np.array([[comb(z,j) for z in row] for row in intersections],dtype=np.int64)
           for j in range(k+1)]
        # Check the scalar action on each degree via nested orthogonal projectors.
        prev=np.zeros((m,m))
        for h in range(k+1):
            H=list(combinations(range(n),h))
            W=np.array([[set(t).issubset(set(row)) for t in H] for row in sets],dtype=float)
            assert np.array_equal(W @ W.T,M[h])
            q,v=np.linalg.qr(W,mode="reduced")
            assert len(H)==comb(n,h) and np.min(abs(np.diag(v)))>1.e-8
            cur=q @ q.T
            P=cur-prev
            for j in range(k+1):
                expected=eigenvalues(n,k,j,h)
                assert np.max(abs(M[j] @ P-expected*P))<1.e-10
            prev=cur
        scenarios=[("random",rng.random(len(r))<.38,rng.random(len(r))<.56),
                   ("parity",r%2==0,s%3==0)]
        if (n,k)==(8,2):
            train=sets[r,0]==0
            test=sets[s,0]==0
            colour=sets[:,0]^sets[:,1]
            interaction=colour[r]==colour[s]
            scenarios.extend([("train",train,train),("test",test,test),
                              ("positive",interaction,interaction),
                              ("negative",interaction,~interaction)])
        for mode,e,u in scenarios:
            t=incident(m,r,s,e,u)
            grams=list(pack(n,other,rank,t[order]))
            assert all(np.array_equal(t.T @ w @ t,g) for w,g in zip(M,grams))
            res,_=projection(n,k,int(e.sum()),int(u.sum()),int((e&u).sum()),grams)
            target=explicit(m,r,s,e,u)
            err=max(abs(float(res[name])-v) for name,v in target.items())
            assert err<1.e-11
            if mode in ("train","test"):
                assert res[mode]==res["projected"]==res["cov"]==Q(3,16)
                assert res["raw_remainder"]==-Q(1,48)
            if mode in ("positive","negative"):
                assert res["train"]==res["test"]==res["projected"]==0
                assert res["residual"]==(1 if mode=="positive" else -1)*Q(4,25)
            tests.append(dict(n=n,k=k,example=mode,rows=len(r),
                              **{j:str(res[j]) for j in ["cov","train","test","projected","residual"]},
                              max_error=err))
    print("synthetic",len(tests),max(t["max_error"] for t in tests))
    save(out,"controls.csv",tests)


def wcs(archive,lab,places,out):
    pop,V=prepare(archive,lab,places)
    ref={key["id"]:v for key,v,_ in unpack(out,"primary")}
    b=Board()
    checks=[]
    for code,name,terms in responses(archive):
        n=len(terms[NAMES[0]])
        if n>13:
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
        tasks=[(Y,(edge["base"],edge["plus"]),list(sectors())),
               (W,b.design(b.inputs(V,src)),b.blocks())]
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
        target=explicit(len(sets),tr,te,e,u)
        err=max(abs(float(ref[code][key])-v) for key,v in target.items())
        assert err<1.e-11
        assert ref[code]["edge"]==Q(int(e.sum()),len(tr))
        assert ref[code]["ring"]==Q(int(u.sum()),len(tr))
        assert ref[code]["joint"]==Q(int((e&u).sum()),len(tr))
        checks.append(dict(id=code,language=name,n=n,rows=len(tr),**target,max_error=err))
    assert len(checks)==6 and sum(t["rows"] for t in checks)==124992
    print("WCS",len(checks),max(t["max_error"] for t in checks))
    save(out,"small.csv",checks)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    synthetic(Path(sys.argv[-1]))
    if len(sys.argv)>2:
        wcs(*[Path(t) for t in sys.argv[1:5]])
