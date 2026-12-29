"""Enumerate all WCS 5/5 splits, precomputing pair scores for each training set."""
from pathlib import Path
from itertools import combinations
from math import comb
from time import monotonic
import csv
import sys
import numpy as np
from numba import njit,prange
from paired import Board,AREAS,prepare,sources,save,sectors,designs,predicted,TOL,original


@njit(parallel=True)
def count(trains,n,idx,a,b,c,d):
    # Each parallel iteration works on one training set and its complement.
    ans=np.zeros((len(trains),9))
    for row in prange(len(trains)):
        seen=np.zeros(n,np.int64)
        jj=np.empty(10,np.int64)
        pos=0
        for i in range(5):
            x=trains[row,i]
            seen[x]=1
            for j in range(i):
                jj[pos]=idx[x,trains[row,j]]
                pos+=1
        size=n-5
        available=np.empty(size,np.int64)
        pos=0
        for t in range(n):
            if not seen[t]:
                available[pos]=t
                pos+=1
        v=np.empty((size,size))
        w=np.empty((size,size))
        f=0.
        g=0.
        for i in range(10):
            for j in range(10):
                f+=a[jj[i],jj[j]]
                g+=c[jj[i],jj[j]]
        for i in range(size):
            for j in range(i+1,size):
                z=idx[available[i],available[j]]
                e=0.
                u=0.
                for r in range(10):
                    e+=b[jj[r],z]
                    u+=d[jj[r],z]
                v[i,j]=e
                w[i,j]=u
        ne=0
        nu=0
        joint=0
        te=0
        tu=0
        se=0.
        su=0.
        # Values near +/-TOL are the only ones close to a decision boundary.
        near_e=0
        near_u=0
        for i in range(size-4):
            for j in range(i+1,size-3):
                e2=f-v[i,j]
                u2=g-w[i,j]
                for k in range(j+1,size-2):
                    e3=e2-v[i,k]-v[j,k]
                    u3=u2-w[i,k]-w[j,k]
                    for l in range(k+1,size-1):
                        e4=e3-v[i,l]-v[j,l]-v[k,l]
                        u4=u3-w[i,l]-w[j,l]-w[k,l]
                        for m in range(l+1,size):
                            e5=e4-v[i,m]-v[j,m]-v[k,m]-v[l,m]
                            u5=u4-w[i,m]-w[j,m]-w[k,m]-w[l,m]
                            pe=e5>TOL
                            pu=u5>TOL
                            ne+=int(pe)
                            nu+=int(pu)
                            joint+=int(pe & pu)
                            te+=int(abs(e5)<=TOL)
                            tu+=int(abs(u5)<=TOL)
                            near_e+=int(abs(e5-TOL)<1.e-14)
                            near_u+=int(abs(u5-TOL)<1.e-14)
                            se+=e5
                            su+=u5
        ans[row,0]=ne
        ans[row,1]=nu
        ans[row,2]=joint
        ans[row,3]=te
        ans[row,4]=tu
        ans[row,5]=se
        ans[row,6]=su
        ans[row,7]=near_e
        ans[row,8]=near_u
    return ans


def mats(Y,x,z,folds):
    f=predicted(x,Y,folds)
    p=predicted(z,Y,folds)
    scale=len(Y)*100
    return np.ascontiguousarray(((f-p).T @ (f+p))/scale),np.ascontiguousarray((2*(f-p).T @ Y)/scale)


def run(raw,edge,ring,out):
    start=monotonic()
    e=original(edge,"id")
    u=original(ring,"code")
    with (out/"splits.csv").open(encoding="utf8") as f:
        prior={int(z["id"]):z for z in csv.DictReader(f)}
    people,V=prepare(*raw)
    board=Board()
    rows=[]
    for area in AREAS:
        src=sources(people,area)
        ed=designs(V,src)
        x,z=board.design(board.inputs(V,src))
        for who in [p for p in people if p.area==area]:
            k,n=who.code,who.n
            ids=np.array(list(combinations(range(n),5)),dtype=np.int64)
            idx=np.zeros((n,n),np.int64)
            i,j=np.triu_indices(n,1)
            idx[i,j]=idx[j,i]=np.arange(len(i))
            a,b=mats(who.B,ed["base"],ed["plus"],list(sectors()))
            c,d=mats(board.W @ who.B,x,z,board.blocks())
            ans=count(ids,n,idx,a,b,c,d)
            per=comb(n-5,5)
            total=per*len(ids)
            assert len(ids)==comb(n,5)
            assert ((ans[:,2]<=ans[:,0])&(ans[:,2]<=ans[:,1])).all()
            assert (ans[:,0]+ans[:,1]-ans[:,2]<=per).all()
            r=ans.sum(axis=0)
            ne,nu,joint,te,tu=map(int,r[:5])
            ge,gu=r[5:7]/total
            err1=abs(ge-float(e[k]["gain"]))
            err2=abs(gu-float(u[k]["gain"]))
            assert max(err1,err2)<1.e-13
            h=prior[k]
            if int(h["exact"]):
                assert [ne,nu,joint]==[int(h[q]) for q in ("edge","ring","both")]
            pe=ne/total
            pu=nu/total
            p=joint/total
            delta=max(abs(q-float(h[t])) for q,t in zip((pe,pu,p),("p_edge","p_ring","p_both")))
            rows.append(dict(id=k,language=who.name,area=area,n=n,training=len(ids),splits=total,
                             edge=ne,ring=nu,both=joint,neither=total-ne-nu+joint,
                             ties_edge=te,ties_ring=tu,near_edge=int(r[7]),near_ring=int(r[8]),
                             gain_edge=ge,gain_ring=gu,error_edge=err1,error_ring=err2,
                             p_edge=pe,p_ring=pu,p_both=p,product=pe*pu,
                             excess=(joint*total-ne*nu)/(total*total),max_mc_diff=delta,
                             train_majority=int(np.sum(2*ans[:,2]>per)),
                             train_zero=int(np.sum(ans[:,2]==0)),train_all=int(np.sum(ans[:,2]==per)),
                             mean_signs=h["mean_signs"]))
            if len(rows)%5==0 or len(rows)==1:
                print(len(rows),round(monotonic()-start,2),sum(t["splits"] for t in rows),flush=True)
                save(out,"census",rows)
    assert len(rows)==79 and sum(t["splits"] for t in rows)==20539777860
    save(out,"census",rows)
    print("complete",round(monotonic()-start,2))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run([Path(p) for p in sys.argv[1:4]],*[Path(p) for p in sys.argv[4:7]])
