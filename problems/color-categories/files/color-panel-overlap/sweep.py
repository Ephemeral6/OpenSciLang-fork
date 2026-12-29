"""Conditional joint probabilities for every overlap of two five-speaker panels."""
from itertools import combinations
from math import comb,factorial
from pathlib import Path
import sys
from time import monotonic
import numpy as np
from numba import njit,prange,get_num_threads,get_thread_id
from transitions import read,write,PAIRS

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-shared-panels"))
from collect import layout,mats,Board,AREAS,prepare,sources,sectors,designs,TOL

# Modified color-shared-panels enumeration: store only two bits per choice
# of training and test panels. Entries for intersecting panels are never read.
@njit(parallel=True)
def labels(trains,n,idx,a,b,c,d,rank):
    # Each parallel iteration works on one training set and its complement.
    ans=np.zeros((len(trains),7),dtype=np.int64)
    packed=np.zeros((len(trains),(len(trains)+3)//4),dtype=np.uint8)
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
                            byte=target//4
                            shift=2*(target%4)
                            code=int(pe)+2*int(pu)
                            packed[row,byte]|=code<<shift
        ans[row,0]=ne
        ans[row,1]=nu
        ans[row,2]=joint
        ans[row,3]=te
        ans[row,4]=tu
        ans[row,5]=near_e
        ans[row,6]=near_u
    return ans,packed


WIDTH=21
MASK=(1<<WIDTH)-1


def links(q):
    # Children of a j-subset are all its extensions by a single element.
    # Fixed j, in colex order, no ragged arrays.
    total=[]
    width=np.array([comb(q,i) for i in range(6)],dtype=np.int64)
    for j in range(4,-1,-1):
        higher,_=layout(q,j+1)
        out=np.empty((width[j],q-j),dtype=np.uint16)
        children=np.repeat(np.arange(len(higher)),j+1)
        higher_ids=np.repeat(higher,j+1,axis=0)
        omit=np.tile(np.arange(j+1),len(higher))
        parent=np.zeros(len(omit),dtype=np.int64)
        for pos in range(j):
            slot=higher_ids[np.arange(len(omit)),pos+(omit<=pos)]
            parent+=np.array([comb(t,pos+1) for t in range(q)])[slot]
        assert np.array_equal(np.bincount(parent),np.full(width[j],q-j))
        assert width[j+1]<65536
        out[:,:]=children[np.argsort(parent)].reshape(out.shape)
        total.append(out.ravel())
    order,_=layout(q)
    return width,np.concatenate(total),order


@njit(inline="always")
def accumulate(out,z):
    a=z&MASK
    b=(z>>WIDTH)&MASK
    c=z>>(2*WIDTH)
    out[0]+=a*a
    out[1]+=a*b
    out[2]+=a*c
    out[3]+=b*b
    out[4]+=b*c
    out[5]+=c*c


@njit(parallel=True)
def sweep(anchors,rank,sizes,child,where,values,transposed):
    # In one orientation values are rows of packed labels. In the other
    # they are a transposed slab of packed bytes. Slabs start on byte boundaries.
    n=rank.shape[0]
    q=n-5
    cap=sizes.max()
    ans=np.zeros((get_num_threads(),6,6),dtype=np.int64)
    for anchor in prange(len(anchors)):
        out=ans[get_thread_id()]
        a=np.empty(cap,dtype=np.int64)
        b=np.empty(cap,dtype=np.int64)
        remain=np.empty(q,dtype=np.int64)
        pos=0
        for t in range(n):
            if pos<5 and anchors[anchor,pos]==t:
                pos+=1
            else:
                remain[t-pos]=t
        for row in range(sizes[5]):
            idx=0
            for r in range(5):
                idx+=rank[remain[where[row,r]],r+1]
            if transposed:
                state=(values[anchor//4,idx]>>(2*(anchor%4)))&3
            else:
                state=(values[anchor,idx//4]>>(2*(idx%4)))&3
            a[row]=(state&1)+(((state>>1)&1)<<WIDTH)+(int(state==3)<<(2*WIDTH))
            accumulate(out[5],a[row])
        offset=0
        for j in range(4,-1,-1):
            for i in range(sizes[j]):
                v=0
                for u in range(q-j):
                    v+=a[child[offset+u]]
                b[i]=v
                offset+=q-j
                accumulate(out[j],v)
            a,b=b,a
    return ans


def moments(n,packed):
    sets,rank=layout(n)
    m=len(sets)
    sizes,child,where=links(n-5)
    assert all(comb(n-5-j,5-j)*factorial(5-j) <= MASK for j in range(6))
    assert all(m*int(sizes[j])*(comb(n-5-j,5-j)*factorial(5-j))**2<2**63
               for j in range(6))
    def unpack(mat):
        output=[]
        for j,t in enumerate(mat):
            denom=factorial(5-j)**2
            assert np.min(t)>=0 and (t%denom==0).all()
            output.append([int(x)//denom for x in t])
        return output
    row=sweep(sets,rank,sizes,child,where,packed,False).sum(axis=0)
    yield "train",unpack(row)
    col=np.zeros((6,6),np.int64)
    step=1024
    for i in range(0,m,step):
        slab=packed[:,i//4:(i+step)//4].T.copy()
        col+=sweep(sets[i:i+step],rank,sizes,child,where,slab,True).sum(axis=0)
    yield "test",unpack(col)


def run(raw,old,out,case,filters):
    start=monotonic()
    assert case in ("primary","start2")
    origin=int(case=="start2")
    pop,V=prepare(*raw)
    board=Board()
    references={int(t["id"]):t for t in read(old/(case+".csv")) if int(t["j"])==5}
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for area in AREAS:
        src=sources(pop,area)
        ed=designs(V,src)
        x,z=board.design(board.inputs(V,src))
        for who in [p for p in pop if p.area==area]:
            n=who.n
            if n<11 or (filters and who.code not in filters):
                continue
            p=references[who.code]
            sets,rank=layout(n)
            idx=np.full((n,n),-1,dtype=np.int64)
            i,j=np.triu_indices(n,1)
            idx[i,j]=idx[j,i]=np.arange(len(i))
            a,b=mats(who.B,ed["base"],ed["plus"],list(sectors(start=origin)))
            c,d=mats(board.W @ who.B,x,z,board.blocks(start=origin))
            h,packed=labels(sets,n,idx,a,b,c,d,rank)
            totals=list(map(int,h.sum(axis=0)))
            assert totals==[int(p[k]) for k in ("edge","ring","both","ties_edge","ties_ring","near_edge","near_ring")]
            for mode,answers in moments(n,packed):
                off=0 if mode=="train" else 2
                for u,v in [(0,0),(0,1),(1,1)]:
                    assert answers[0][PAIRS.index((u,v))]==int(p[f"g{u+off}{v+off}"])
                assert [answers[-1][j] for j in (0,3,5)]==totals[:3]
                for degree,vals in enumerate(answers):
                    rows.append(dict(id=who.code,language=who.name,area=area,n=n,
                                     edge=totals[0],ring=totals[1],both=totals[2],
                                     fixed=mode,degree=degree,
                                     **{f"g{u}{v}":val for (u,v),val in zip(PAIRS,vals)}))
            del packed
            print(case,len(rows)//12,who.name,n,round(monotonic()-start,2),flush=True)
    assert len(rows)==12*(len(filters) if filters else 78)
    write(out/(case+"_moments.csv"),rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run([Path(a) for a in sys.argv[1:4]],Path(sys.argv[4]),Path(sys.argv[5]),
        sys.argv[6],set(map(int,sys.argv[7:])))
