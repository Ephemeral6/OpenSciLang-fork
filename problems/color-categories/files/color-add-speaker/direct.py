"""Independent small-n census by direct panel predictions and dense loss products.
This does not call the C++ enumerator or its pair-by-pair score formula.
"""
from math import comb
from pathlib import Path
import sys
import numpy as np

from driver import Board,AREAS,prepare,sources,save,sectors,designs,TOL
from describe import source


def all_groups(n):
    # Assemble all pair means with a literal indicator matrix for each subset.
    idx=np.arange(1<<n)
    mask=((idx[:,None]>>np.arange(n,dtype=int))&1).astype(float)
    count=mask.sum(axis=1).astype(int)
    i,j=np.triu_indices(n,1)
    x=mask[:,i]*mask[:,j]
    x/=np.maximum(x.sum(axis=1),1)[:,None]
    assert np.max(np.abs(x[count>=2].sum(axis=1)-1))<2e-15
    return idx,count,x


def predict(Y,x,z,folds,weights):
    # Each column is a separate group-mean response. Fit by centered, scaled QR.
    actual=Y @ weights.T
    fitted=[]
    for X in (x,z):
        f=np.empty_like(actual)
        for tr,te in folds:
            raw=(X-X[tr].mean(axis=0))/X[tr].std(axis=0)
            q,r=np.linalg.qr(raw[tr],mode="reduced")
            assert np.linalg.cond(r)<1e6
            avg=actual[tr].mean(axis=0)
            b=np.linalg.solve(r,q.T @ (actual[tr]-avg))
            f[te]=avg+raw[te] @ b
        fitted.append(f)
    a,b=fitted
    gap=(a-b).T.copy()
    constant=((a+b)*(a-b)).sum(axis=0)/len(Y)
    return constant,(-2/len(Y))*gap,actual


def census(n,t,languages,idx,cnt,results,code):
    tests=idx[cnt==t]
    totals=np.zeros((n+1,4),dtype=np.int64)
    margins=np.full((n+1,2),np.inf)
    for i in range(0,len(tests),96):
        test=tests[i:i+96]
        mask=(idx[:,None]&test[None,:])==0
        mask &= cnt[:,None]>=2
        left,right=np.nonzero(mask)
        wins=[]
        for j,(bias,delta,actual) in enumerate(languages):
            values=bias[:,None]+delta @ actual[:,test]
            gain=values[left,right]
            good=gain>TOL
            wins.append(good)
            totals[:,j]+=np.bincount(cnt[left[good]],minlength=n+1)
            np.minimum.at(margins[:,j],cnt[left],np.abs(gain-TOL))
            assert np.isfinite(gain).all()
        joint=wins[0]&wins[1]
        flags=np.zeros_like(mask)
        flags[left[joint],right[joint]]=True
        totals[:,2]+=np.bincount(cnt[left[joint]],minlength=n+1)
        g,h=left[joint],right[joint]
        for j in range(n):
            present=(g & (1<<j))>0
            old=flags[g^(1<<j),h]
            totals[:,3]+=np.bincount(cnt[g[present&old]],minlength=n+1)
    info=[]
    for m in range(2,n-t+1):
        ref=results[code,m]
        assert list(totals[m])==[ref[k] for k in ("edge","ring","both","retained")],(code,t,m,totals[m],ref)
        info.append(dict(id=code,language=ref["language"],n=n,t=t,m=m,
                    splits=comb(n,t)*comb(n-t,m),trials=ref["trials"],edge=int(totals[m,0]),
                    ring=int(totals[m,1]),both=int(totals[m,2]),retained=int(totals[m,3]),
                    min_edge_margin=float(margins[m,0]),min_ring_margin=float(margins[m,1])))
    return info


def run(raw,original,out):
    people,V=prepare(*raw)
    board=Board()
    ref={t:source(original,t) for t in (5,2)}
    rows=[]
    for g in AREAS:
        src=sources(people,g)
        e=designs(V,src)
        a,b=board.design(board.inputs(V,src))
        for who in [p for p in people if p.area==g and p.n<=14]:
            idx,cnt,r=all_groups(who.n)
            arr=(predict(who.B,e["base"],e["plus"],list(sectors()),r),
                 predict(board.W @ who.B,a,b,board.blocks(),r))
            for t in (5,2):
                rows+=census(who.n,t,arr,idx,cnt,ref[t],who.code)
            print("checked",who.code,who.n,flush=True)
            del arr,r
    save(out,"direct",rows)
    print(len(rows),sum(t["splits"] for t in rows),sum(t["trials"] for t in rows))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run([Path(p) for p in sys.argv[1:4]],Path(sys.argv[4]),Path(sys.argv[5]))
