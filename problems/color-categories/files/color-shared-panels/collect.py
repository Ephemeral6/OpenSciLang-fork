"""Joint WCS wins by training and test panel. Only aggregate moments are saved."""
import csv
from itertools import combinations
from math import comb
from pathlib import Path
import sys
import numpy as np
from numba import njit,prange,get_num_threads,get_thread_id

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-one-split"))
from census import mats
from paired import Board,AREAS,prepare,sources,save,sectors,designs,TOL
from inputs import screen


# Modified from color-one-split/census.py. The colex index of the test
# set allows direct accumulation of its two sums without storing split labels.
@njit(parallel=True)
def count(trains,n,idx,a,b,c,d,rank):
    # Each parallel iteration works on one training set and its complement.
    ans=np.zeros((len(trains),7),dtype=np.int64)
    cols=np.zeros((get_num_threads(),len(trains),3),dtype=np.int64)
    for row in prange(len(trains)):
        worker=get_thread_id()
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
        # Values near +TOL are the only ones close to a decision boundary.
        near_e=0
        near_u=0
        for i in range(size-4):
            for j in range(i+1,size-3):
                i0=rank[available[i],1]+rank[available[j],2]
                e2=f-v[i,j]
                u2=g-w[i,j]
                for k in range(j+1,size-2):
                    i1=i0+rank[available[k],3]
                    e3=e2-v[i,k]-v[j,k]
                    u3=u2-w[i,k]-w[j,k]
                    for l in range(k+1,size-1):
                        i2=i1+rank[available[l],4]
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
                            target=i2+rank[available[m],5]
                            cols[worker,target,0]+=int(pe)
                            cols[worker,target,1]+=int(pu)
                            cols[worker,target,2]+=1
        ans[row,0]=ne
        ans[row,1]=nu
        ans[row,2]=joint
        ans[row,3]=te
        ans[row,4]=tu
        ans[row,5]=near_e
        ans[row,6]=near_u
    return ans,cols


def layout(n,k=5):
    sets=np.array(list(combinations(range(n),k)),dtype=np.int64)
    rank=np.array([[comb(i,j) for j in range(k+1)] for i in range(n)],dtype=np.int64)
    labels=sum(rank[sets[:,j],j+1] for j in range(k))
    assert np.array_equal(np.sort(labels),np.arange(len(sets)))
    order=np.argsort(labels)
    return sets[order],rank


def pack(n,sets,rank,counts):
    # Order of columns: E training, U training, E testing, U testing.
    k=sets.shape[1]
    assert counts.shape==(len(sets),4)
    limit=len(sets)*comb(n-k,k)
    assert min(counts.ravel())>=0 and max(counts.ravel())<=comb(n-k,k)
    assert max(comb(k,j)*limit**2 for j in range(k+1))<2**63
    for j in range(k+1):
        z=np.zeros((comb(n,j),4),dtype=np.int64)
        for indices in combinations(range(k),j):
            if not j:
                z[0]=counts.sum(axis=0)
            else:
                label=sum(rank[sets[:,i],p+1] for p,i in enumerate(indices))
                np.add.at(z,label,counts)
        assert np.array_equal(z.sum(axis=0),comb(k,j)*counts.sum(axis=0))
        yield z.T @ z


def signatures(people,V,origin,case):
    board=Board()
    for area in AREAS:
        src=sources(people,area)
        ed=designs(V,src)
        x,z=board.design(board.inputs(V,src))
        for who in [p for p in people if p.area==area]:
            n=who.n
            sets,rank=layout(n)
            idx=np.full((n,n),-1,dtype=np.int64)
            i,j=np.triu_indices(n,1)
            idx[i,j]=idx[j,i]=np.arange(len(i))
            a,b=mats(who.B,ed["base"],ed["plus"],list(sectors(start=origin)))
            c,d=mats(board.W @ who.B,x,z,board.blocks(start=origin))
            bytrain,workers=count(sets,n,idx,a,b,c,d,rank)
            bytest=workers.sum(axis=0)
            per=comb(n-5,5)
            assert (bytest[:,2]==per).all()
            assert np.array_equal(bytrain[:,:2].sum(axis=0),bytest[:,:2].sum(axis=0))
            assert (bytrain[:,2]<=bytrain[:,:2].min(axis=1)).all()
            assert (bytrain[:,0]+bytrain[:,1]-bytrain[:,2]<=per).all()
            sums=list(map(int,bytrain.sum(axis=0)))
            ne,nu,joint,te,tu,close_e,close_u=sums
            key=dict(case=case,id=who.code,language=who.name,area=area,n=n)
            summary=dict(**key,splits=len(sets)*per,edge=ne,ring=nu,both=joint,
                         ties_edge=te,ties_ring=tu,near_edge=close_e,near_ring=close_u)
            blocks=list(pack(n,sets,rank,np.column_stack((bytrain[:,:2],bytest[:,:2]))))
            yield summary,blocks


def run(raw,old,out,which):
    with (old/"census.csv").open(encoding="utf8") as f:
        reference={int(t["id"]):t for t in csv.DictReader(f)}
    people,V=prepare(*raw)
    variants=[("primary",0,people),("start2",1,people),("start3",2,people),
              ("start4",3,people),("screen",0,screen(people))]
    assert which in [t[0] for t in variants]+["all"]
    for case,origin,pop in variants:
        if which not in ("all",case):
            continue
        rows=[]
        for info,blocks in signatures(pop,V,origin,case):
            if case=="primary":
                row=reference[info["id"]]
                for key in ("n","splits","edge","ring","both","ties_edge","ties_ring","near_edge","near_ring"):
                    assert int(row[key])==info[key],(info["id"],key,row[key],info[key])
            for j,M in enumerate(blocks):
                entries={f"g{a}{b}":int(M[a,b]) for a in range(4) for b in range(a,4)}
                rows.append(dict(**info,j=j,**entries))
            if len(rows)%60==0 or len(rows)==6:
                print(case,len(rows)//6,"languages",flush=True)
        assert len(rows)==6*len(pop)
        save(out,case,rows)
        print(case,"finished",len(pop),flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run([Path(p) for p in sys.argv[1:4]],Path(sys.argv[4]),Path(sys.argv[5]),
        sys.argv[6] if len(sys.argv)>6 else "all")
