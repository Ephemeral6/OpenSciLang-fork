"""Optional extra independence move in observed coordinates, after each sweep."""
from math import log
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from time import perf_counter
import argparse
import numpy as np
from numba import njit

from pilot import problem,write,target,forward,inverse
from runs import initial,seeds,main_stats,STATS,CONFIGS
from stretch import update,sample,sector


def propose(r,rng,size):
    v=r.y+r.sigma*rng.normal(size=(size,3))
    b=rng.normal(0.,.021,size)
    z=rng.uniform(-1.,1.,size)
    f=2*rng.beta(1.5,2.5,size=size)
    side=rng.choice([-1.,1.],size=size)
    a=inverse(r,v,b,z,f,side)
    a[:,2:4]-=360*rng.integers(0,2,size=(size,2))
    return np.ascontiguousarray(a)


@njit
def logweight(a,d):
    u,v,w,ell,p,sgn=forward(a,d)
    return -1.5*log((u*u+v*v+w*w)/d[2]**2)-.5*((ell-d[9])/d[10])**2


@njit(nogil=True)
def mix(start,d,seed,block,offers,walker,logu,correct):
    n=len(start)
    sweeps=len(offers)
    assert sweeps%block==0 and block%20==0
    np.random.seed(seed)
    x=start.copy()
    lp=np.array([target(t,d) for t in x])
    assert np.isfinite(lp).all()
    order=np.arange(n)
    z=np.empty(n)
    u=np.empty(n)
    partner=np.empty(n,dtype=np.int64)
    trial=np.empty(6)
    nb=sweeps//block
    kept=np.empty((sweeps//20,n))
    branch=np.empty((sweeps//20,n),np.int8)
    stats=np.zeros((nb,17),np.int64)
    moves=np.zeros((nb,n),np.int64)
    extra=np.zeros((nb,4))
    jumps=np.zeros((nb,19),np.int64)
    who=np.zeros((nb,n),np.int64)
    for j in range(sweeps):
        ib=j//block
        np.random.shuffle(order)
        for k in range(n):
            partner[k]=np.random.randint(0,n//2)
            z[k]=.5*(1.+np.random.random())**2
            u[k]=np.random.random()
        update(x,lp,d,order,partner,z,u,trial,stats[ib],moves[ib])
        k=walker[j]
        y=offers[j]
        value=target(y,d)
        jumps[ib,0]+=1
        if np.isfinite(value):
            jumps[ib,1]+=1
            if not correct or logu[j]<logweight(y,d)-logweight(x[k],d):
                jumps[ib,2]+=1
                a=sector(x[k,1])
                b=sector(y[1])
                jumps[ib,3+4*a+b]+=1
                if a!=b:
                    who[ib,k]+=1
                lp[k]=value
                x[k]=y
        if (j+1)%20==0:
            ix=j//20
            for k in range(n):
                kept[ix,k]=x[k,5]
                branch[ix,k]=sector(x[k,1])
                f=forward(x[k],d)
                extra[ib,0]+=f[4]<=.7
                extra[ib,1]+=f[5]
                extra[ib,2]+=lp[k]
                extra[ib,3]+=1
    return x,kept,branch,stats,moves,extra,jumps,who


def jump_stats(jumps,who):
    v=jumps.sum(axis=0)
    a=v[3:].reshape(4,4)
    assert int(v[2])==a.sum() and a.sum()-np.trace(a)==who.sum()
    return [*v[:3],who.sum(),np.count_nonzero(who.sum(axis=0))]


def proposal_seed(name,k):
    return int(np.random.SeedSequence([100220,CONFIGS.index(name),k]).generate_state(1)[0])


def case(data,name,k,sweeps,version):
    start=perf_counter()
    r,grid,d=data
    a,b,c,e=seeds(name,k)
    n=200
    block=10000
    first=initial(r,grid,name,a,n)
    _,pilot,_,_,_,_=sample(first,d,b,10000,5000,15,10000,True)
    center=np.median(pilot.reshape(-1,6),axis=0)
    x0=np.ascontiguousarray(center+np.random.default_rng(c).normal(size=(n,6))*.001)
    seed=proposal_seed(name,k)
    rng=np.random.default_rng(seed)
    points=propose(r,rng,sweeps)
    select=rng.integers(0,n,size=sweeps)
    logu=np.log(np.maximum(1e-300,rng.random(sweeps)))
    out=[]
    timeline=[]
    flow=[]
    for correct in version:
        _,q,br,stats,changes,extra,jumps,who=mix(x0,d,e,block,points,select,logu,correct)
        ib=sweeps//2//block
        j=sweeps//40
        info=main_stats(q[j:],br[j:],stats[ib:],changes[ib:],extra[ib:],sweeps*n//2)
        more=jump_stats(jumps[ib:],who[ib:])
        heading=[name,k,int(correct),seed]
        out.append([*heading,*info,*more])
        for m in range(sweeps//block):
            ix=slice(m*block//20,(m+1)*block//20)
            sel=slice(m,m+1)
            det=main_stats(q[ix],br[ix],stats[sel],changes[sel],extra[sel],n*block)
            timeline.append([*heading,(m+1)*block,int(m>=ib),*det,*jump_stats(jumps[sel],who[sel])])
        for i,row in enumerate(jumps[ib:,3:].sum(axis=0).reshape(4,4)):
            flow.append([*heading,i,*row])
        print(name,k,"weighted",correct,*(round(v,6) for v in [info[3],info[-2],*more]),
              "elapsed",round(perf_counter()-start,1),flush=True)
    return out,timeline,flow


def main(root,dest,configs,rep,workers,version,sweeps):
    data=problem(root)
    dest.mkdir(parents=True,exist_ok=False)
    assert sweeps%20000==0
    head="start replicate corrected proposal_seed "
    tail=STATS+" offered eligible accepted_jump jump_changes jump_walkers"
    columns=[("extra",head+tail),("extra_trajectory",head+"sweep retained "+tail),
             ("extra_flow",head+"origin to_pa to_po to_na to_no")]
    result={}
    tic=perf_counter()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(case,data,tag,k,sweeps,version):(tag,k)
                 for k in range(rep) for tag in configs}
        for future in as_completed(futures):
            result[futures[future]]=future.result()
            for i,(name,label) in enumerate(columns):
                write(dest/(name+".csv"),label,(t for j in sorted(result) for t in result[j][i]))
            print(len(result),"of",len(futures),round(perf_counter()-tic,2),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("dest",type=Path)
    p.add_argument("--rep",type=int,default=8)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--version",nargs="+",type=int,choices=(0,1),default=[1,0])
    p.add_argument("--sweeps",type=int,default=400000)
    p.add_argument("--configs",nargs="+",choices=CONFIGS,default=["grid"])
    main(**vars(p.parse_args()))
