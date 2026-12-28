"""Paired production chains at physically identical starts, in four angle copies."""
from pathlib import Path
import sys
from math import atan2,cos
import numpy as np
from numba import njit

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE/"wide-harps-tails"))
from states import problem as data22,write,rows
from pilot import problem as data1,forward,target,DEG
from stretch import update,sector,sample
from refresh import propose,logweight

IDS=(17,22,1)
MOVES=("stretch","copy","independent")
SHIFTS=("original","omega","nu","both")
N=200
STEP=.001
BOX=2000


def problem(root,i):
    assert i in IDS
    if i==1:
        return data1(root)
    return data22(root,i)


def seeds(i,k):
    return [int(v) for v in np.random.SeedSequence([230728,i,k]).generate_state(6)]


def prepare(data,i,k):
    r,grid,d=data
    a,b,c,turn,off,pick=seeds(i,k)
    init=grid+np.random.default_rng(a).normal(size=(N,6))*.01
    _,draws,s,st,mov,ext=sample(init,d,b,10000,5000,15,10000,True)
    center=np.median(draws.reshape(-1,6),axis=0)
    start=np.ascontiguousarray(center+np.random.default_rng(c).normal(size=(N,6))*.001)
    assert ((start[:,2:4]>0)&(start[:,2:4]<360)).all()
    return center,start


def translated(x,shift):
    a=x.copy()
    assert shift in SHIFTS
    if shift in ("omega","both"):
        a[:,2]-=360.
    if shift in ("nu","both"):
        a[:,3]-=360.
    return a


def choices(r,i,k,sweeps):
    a,b,c,turn,off,pick=seeds(i,k)
    rng=np.random.default_rng(pick)
    walkers=rng.integers(0,N,size=sweeps)
    uniform=np.log(np.maximum(rng.random(sweeps),1.e-300))
    flip=rng.integers(0,4,size=sweeps)
    offers=propose(r,np.random.default_rng(off),sweeps)
    return turn,walkers,uniform,flip,offers


@njit
def copy_move(x,p,code):
    # Uniform random representative in (-360,360) for each of two angles.
    for j in range(2):
        if (code>>j)&1:
            old=x[p,2+j]
            if old>0:
                x[p,2+j]=old-360.
            elif old<0:
                x[p,2+j]=old+360.


@njit
def collect_orbit(a,d,row):
    geo=forward(a,d)
    eta=atan2(d[1]*cos(a[1]*DEG),d[0])/DEG
    k=int(round((a[2]+a[3]-eta)/360.))
    assert -2<=k<=2
    row[k+2]+=1
    row[5+sector(a[1])]+=1
    row[9]+=geo[5]
    row[10]+=geo[4]<=.7
    row[11]+=(a[2]>0 and a[3]>0)
    F=2-(1-a[0]**2)/(1+a[0]*cos(a[3]*DEG))
    row[12]+=F<.1
    row[13]+=geo[4]<.2
    row[14]+=a[5]>=0 and F<.1
    row[15]+=a[5]>=0 and geo[4]<.2


@njit(nogil=True)
def run(start,d,kind,block,seed,walkers,uniform,flip,offers):
    sweeps=len(walkers)
    assert sweeps%(block*2)==0 and block%20==0
    np.random.seed(seed)
    x=start.copy()
    n=len(x)
    lp=np.array([target(t,d) for t in x])
    assert np.isfinite(lp).all()
    order=np.arange(n)
    buddy=np.empty(n,dtype=np.int64)
    stretch=np.empty(n)
    u=np.empty(n)
    trial=np.empty(6)
    nb=sweeps//block
    stats=np.zeros((nb,17),np.int64)
    changes=np.zeros((nb,n),np.int64)
    angles=np.zeros((nb,16),np.int64)
    moves=np.zeros((nb,2),np.int64)
    kept=np.empty((sweeps//20,n))
    for j in range(sweeps):
        b=j//block
        np.random.shuffle(order)
        for k in range(n):
            buddy[k]=np.random.randint(0,n//2)
            stretch[k]=.5*(1.+np.random.random())**2
            u[k]=np.random.random()
        update(x,lp,d,order,buddy,stretch,u,trial,stats[b],changes[b])
        p=walkers[j]
        if kind==1:
            copy_move(x,p,flip[j])
            lp[p]=target(x[p],d)
            assert np.isfinite(lp[p])
            moves[b,0]+=1
            moves[b,1]+=flip[j]!=0
        if kind==2:
            y=offers[j]
            val=target(y,d)
            if np.isfinite(val):
                moves[b,0]+=1
                if uniform[j]<logweight(y,d)-logweight(x[p],d):
                    moves[b,1]+=1
                    lp[p]=val
                    x[p]=y
        if (j+1)%20==0:
            for k in range(n):
                kept[j//20,k]=x[k,5]
                collect_orbit(x[k],d,angles[b])
    return x,kept,stats,changes,angles,moves
