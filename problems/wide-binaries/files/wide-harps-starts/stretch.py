"""Randomly split two-group stretch transitions. One seed per full run."""
import numpy as np
from math import log
from numba import njit
from pilot import target,forward


@njit
def sector(inc):
    if inc>0:
        return 0 if inc<90 else 1
    return 2 if inc>-90 else 3


@njit
def update(pos,lp,d,order,buddy,z,u,candidate,stats,changes):
    h=len(pos)//2
    for half in range(2):
        for j in range(half*h,(half+1)*h):
            p=order[j]
            q=order[(1-half)*h+buddy[j]]
            a=sector(pos[p,1])
            for k in range(6):
                candidate[k]=pos[q,k]+z[j]*(pos[p,k]-pos[q,k])
            val=target(candidate,d)
            if log(max(1e-300,u[j]))<val-lp[p]+5*log(z[j]):
                for k in range(6):
                    pos[p,k]=candidate[k]
                lp[p]=val
                stats[0]+=1
                b=sector(candidate[1])
                if b!=a:
                    stats[1+a*4+b]+=1
                    changes[p]+=1


@njit(nogil=True)
def sample(initial,d,seed,sweeps,discard,thin,block,pilot):
    n=len(initial)
    assert n%2==0 and sweeps%block==0 and discard<sweeps
    np.random.seed(seed)
    positions=initial.copy()
    lp=np.empty(n)
    for j in range(n):
        lp[j]=target(positions[j],d)
        assert np.isfinite(lp[j])
    order=np.arange(n)
    buddy=np.empty(n,dtype=np.int64)
    z=np.empty(n)
    u=np.empty(n)
    candidate=np.empty(6)
    steps=(sweeps-discard)//thin
    kept=np.empty((steps,n,6 if pilot else 1))
    sectors=np.empty((steps,n),np.int8)
    stats=np.zeros((sweeps//block,17),np.int64)
    changes=np.zeros((sweeps//block,n),np.int64)
    extra=np.zeros((sweeps//block,4))
    count=0
    for step in range(1,sweeps+1):
        ib=(step-1)//block
        np.random.shuffle(order)
        for j in range(n):
            buddy[j]=np.random.randint(0,n//2)
            z[j]=.5*(1.+np.random.random())**2
            u[j]=np.random.random()
        update(positions,lp,d,order,buddy,z,u,candidate,stats[ib],changes[ib])
        if step>discard and (step-discard)%thin==0:
            for j in range(n):
                sectors[count,j]=sector(positions[j,1])
                if pilot:
                    for k in range(6):
                        kept[count,j,k]=positions[j,k]
                else:
                    kept[count,j,0]=positions[j,5]
                    geo=forward(positions[j],d)
                    extra[ib,0]+=geo[4]<=.7
                    extra[ib,1]+=geo[5]
                    extra[ib,2]+=lp[j]
                    extra[ib,3]+=1
            count+=1
    assert count==steps
    return positions,kept,sectors,stats,changes,extra


def inputs(seed):
    """Recreate one complete update's proposals in independent Python."""
    rand=np.random.RandomState(seed)
    def draw(n):
        order=np.arange(n)
        rand.shuffle(order)
        buddy=[]
        z=[]
        u=[]
        for _ in range(n):
            buddy.append(rand.randint(0,n//2))
            z.append(.5*(1+rand.random_sample())**2)
            u.append(rand.random_sample())
        return order,np.array(buddy),np.array(z),np.array(u)
    return draw
