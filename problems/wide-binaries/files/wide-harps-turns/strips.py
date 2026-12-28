"""Replay each stretch-only production path and audit accepted half-turn intervals."""
from math import floor,log
from time import perf_counter
from pathlib import Path
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np
from numba import njit
from collect import named,fields,SWEEPS
from paired import (IDS,N,SHIFTS,STEP,BOX,prepare,problem,seeds,translated,
                    target,sector,write,forward)
from simulate import BLOCK


@njit(nogil=True)
def audit(x0,d,seed,sweeps):
    n=len(x0)
    np.random.seed(seed)
    x=x0.copy()
    lp=np.array([target(t,d) for t in x])
    base=floor((x[0,2]+x[0,3])/180.)
    lo,hi=720.,-720.
    for a in x:
        f=a[2]+a[3]
        assert floor(f/180.)==base
        lo=min(f,lo)
        hi=max(f,hi)
    assert lo>180.*base and hi<180.*(base+1)
    order=np.arange(n)
    partner=np.empty(n,dtype=np.int64)
    z=np.empty(n)
    u=np.empty(n)
    trial=np.empty(6)
    h=n//2
    ng=sweeps//BLOCK
    kept=np.empty((sweeps//40,n))
    # total proposals, out of starting band, finite outside, accepted,
    # accepted outside, sign changes, sector changes, exact endpoints
    record=np.zeros((ng,8),np.int64)
    first=np.zeros(13)
    moved=False
    for step in range(sweeps):
        ib=step//BLOCK
        np.random.shuffle(order)
        for j in range(n):
            partner[j]=np.random.randint(0,h)
            z[j]=.5*(1.+np.random.random())**2
            u[j]=np.random.random()
        for half in range(2):
            for j in range(half*h,(half+1)*h):
                p=order[j]
                q=order[(1-half)*h+partner[j]]
                for k in range(6):
                    trial[k]=x[q,k]+z[j]*(x[p,k]-x[q,k])
                s=trial[2]+trial[3]
                band=floor(s/180.)
                old=floor((x[p,2]+x[p,3])/180.)
                foreign=band!=base
                y=target(trial,d)
                a=log(max(1e-300,u[j]))
                ll=y-lp[p]+5*log(z[j])
                record[ib,0]+=1
                record[ib,1]+=foreign
                record[ib,2]+=foreign and np.isfinite(y)
                if not moved:
                    assert 180.*(base-1)<s<180.*(base+2)
                if a<ll:
                    if foreign and not moved:
                        assert abs(band-base)==1
                        assert s!=180.*band
                        moved=True
                        geo=forward(trial,d)
                        first[0]=step+1
                        first[1]=j+1
                        first[2]=p
                        first[3]=base
                        first[4]=band
                        first[5]=s
                        first[6]=trial[1]
                        first[7]=geo[5]
                        first[8]=geo[3]
                        first[9]=geo[0]
                        first[10]=geo[1]
                        first[11]=geo[2]
                        first[12]=trial[5]
                    record[ib,3]+=1
                    record[ib,4]+=foreign
                    record[ib,5]+=(old-band)%2!=0
                    record[ib,6]+=sector(trial[1])!=sector(x[p,1])
                    record[ib,7]+=s==180.*band
                    lo=min(lo,s)
                    hi=max(hi,s)
                    for k in range(6):
                        x[p,k]=trial[k]
                    lp[p]=y
        if step>=sweeps//2 and (step+1)%20==0:
            for p in range(n):
                kept[step//20-sweeps//40,p]=x[p,5]
    return base,lo,hi,record,first,kept


def check(root,i,k,shift,main,start):
    d,origin=start
    x=translated(origin,shift)
    base,lo,hi,rec,first,y=audit(x,d,seeds(i,k)[3],SWEEPS)
    assert rec[:,0].sum()==N*SWEEPS and rec[:,7].sum()==0
    h=np.bincount(np.floor((y.ravel()+1.)/STEP).astype(int),minlength=BOX)
    with np.load(main/(named(i,k,"stretch",shift)+".npz"),allow_pickle=False) as f:
        np.testing.assert_array_equal(h,f["hist"])
        for b,row in zip(rec,f["blocks"]):
            val=fields(row)
            assert b[3]==round(val["acceptance"]*N*BLOCK)
            assert b[6]==val["sector_switches"]
    row=[i,k,shift,base,lo,hi,*rec.sum(axis=0)]
    event=[i,k,shift,*first] if first[0] else [i,k,shift,0,*([""]*12)]
    return row,event


def tests():
    from fractions import Fraction as F
    # Endpoints 0,1 excluded for both walkers. Verify all later accepted
    # states in the actual run separately. This finite grid is only a test.
    levels=[F(k,32) for k in range(1,32)]
    vals=[q+F(j,32)*(p-q) for p in levels for q in levels for j in range(16,65)]
    assert min(vals)>-1 and max(vals)<2
    x=F(1,32)+F(9,4)*(F(31,32)-F(1,32))
    assert x>2
    return [[len(vals),str(min(vals)),str(max(vals)),str(x)]]


def main(root,main,out,workers,reps):
    out.mkdir(parents=True,exist_ok=True)
    data={i:problem(root,i) for i in IDS}
    cases=[(i,k) for k in range(reps) for i in IDS]
    starts={(i,k):(data[i][2],prepare(data[i],i,k)[1]) for i,k in cases}
    jobs=[(root,i,k,s,main,starts[i,k]) for i,k in cases for s in SHIFTS]
    begin=perf_counter()
    results=[]
    def save(r):
        results.append(r)
        print(len(results),len(jobs),r[0][:6],r[0][10:13],round(perf_counter()-begin,1),flush=True)
    save(check(*jobs[0]))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        fut=[pool.submit(check,*args) for args in jobs[1:]]
        for j in as_completed(fut):
            save(j.result())
    results.sort(key=lambda r:(r[0][0],r[0][1],SHIFTS.index(r[0][2])))
    write(out/"strips.csv","pilot rep translation band minimum maximum proposals outside finite_outside "
          "accepted accepted_outside sign_changes sector_changes boundary_hits",[v for v,_ in results])
    write(out/"exit.csv","pilot rep translation step proposal walker initial_band new_band sum inc "
          "positive_projection depth vx vy vz Gamma",[v for _,v in results])
    write(out/"strip_test.csv","cases minimum maximum wider_step",tests())


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("main",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--reps",type=int,default=8)
    main(**vars(p.parse_args()))
