"""Isolate the first boundary-dependent transition using one common coordinate system."""
from pathlib import Path
from math import log
import sys
import numpy as np
from numba import njit

from paired import (IDS,N,SHIFTS,MOVES,problem,seeds,prepare,translated,
                    target,forward,choices,run,write,sample,copy_move)

ORDER="eccen inc omega nu b Gamma"


@njit
def licensed(a,b):
    # In common coordinates the native box for a shifted angle is (0,720).
    return (-360.<a<360. if not b else 0.<a<720.)


@njit
def membership(t):
    mask=0
    for q in range(4):
        if licensed(t[2],q&1) and licensed(t[3],q&2):
            mask+=1<<q
    return mask


@njit
def density(t,d):
    # Use the same floating-point evaluation for every allowed chart.
    if abs(t[2])<360 and abs(t[3])<360:
        return target(t,d)
    a=t.copy()
    for c in (2,3):
        if a[c]>=360.:
            a[c]-=360.
    return target(a,d)


@njit(nogil=True)
def witness(start,d,seed,sweeps):
    n=len(start)
    x=start.copy()
    np.random.seed(seed)
    lp=np.array([target(t,d) for t in x])
    assert np.isfinite(lp).all()
    for a in x:
        assert membership(a)==15
    order=np.arange(n)
    partner=np.empty(n,dtype=np.int64)
    z=np.empty(n)
    u=np.empty(n)
    cand=np.empty(6)
    asym=0
    accepted=0
    h=n//2
    for j in range(sweeps):
        np.random.shuffle(order)
        for k in range(n):
            partner[k]=np.random.randint(0,n//2)
            z[k]=.5*(1.+np.random.random())**2
            u[k]=np.random.random()
        for half in range(2):
            for k in range(half*h,(half+1)*h):
                p=order[k]
                q=order[(1-half)*h+partner[k]]
                for m in range(6):
                    cand[m]=x[q,m]+z[k]*(x[p,m]-x[q,m])
                mask=membership(cand)
                if not mask:
                    continue
                asym+=mask!=15
                val=density(cand,d)
                loga=val-lp[p]+5*log(z[k])
                logu=log(max(1.e-300,u[k]))
                if logu<loga:
                    if mask!=15:
                        return (j+1,k+1,p,q,mask,asym,accepted,z[k],logu,loga,
                                x[p].copy(),x[q].copy(),cand.copy())
                    x[p]=cand
                    lp[p]=val
                    accepted+=1
    return (0,0,-1,-1,0,asym,accepted,0.,0.,0.,cand.copy(),cand.copy(),cand.copy())


def check_witness(r,d,origin,seed,limit):
    result=witness(origin,d,seed,limit)
    j,k,p,q,mask,asym,accepted,z,logu,loga,a,b,y=result
    if j==0:
        return [0,0,-1,-1,0,asym,accepted,*([""]*22)]
    test=0
    err=0.
    for i,label in enumerate(SHIFTS):
        x,t,cand=translated(np.stack([a,b,y]),label)
        alt=t+z*(x-t)
        assert np.max(abs(alt-cand))<1.e-10
        h=target(cand,d)-target(x,d)+5*log(z)
        if np.isfinite(h):
            assert abs(h-loga)<1.e-6
            err=max(err,abs(h-loga))
        if logu<h:
            test|=1<<i
    assert mask==test and 0<test<15
    return [*result[:10],err,*a,*b,*y]


def consistency(data,i,origin,k):
    # Two previous implementations are tested against the new transition.
    from refresh import mix
    r,_,d=data
    ss=2000
    args=choices(r,i,k,ss)
    a=run(origin,d,0,1000,*args)
    b=sample(origin,d,args[0],ss,0,20,1000,False)
    for x,y in zip(a[:4],(b[0],b[1][:,:,0],b[3],b[4])):
        np.testing.assert_array_equal(x,y)
    v,w,l,c,f=args
    p=run(origin,d,2,1000,*args)
    q=mix(origin,d,v,1000,f,w,l,True)
    for x,y in zip(p[:4],(q[0],q[1],q[3],q[4])):
        np.testing.assert_array_equal(x,y)
    # Forcing no copy flips has no effect, even with log density recomputed.
    noop=run(origin,d,1,1000,v,w,l,np.zeros_like(c),f)
    for x,y in zip(a[:5],noop[:5]):
        np.testing.assert_array_equal(x,y)
    # Off null boundaries every physically equivalent angular representative
    # is reached exactly once among the four fair flip codes.
    worst=0.
    err=0.
    wrong=0.
    count=0
    for shift in SHIFTS:
        start=translated(origin,shift)
        for j,ref in enumerate(origin):
            states=set()
            for code in range(4):
                y=start[j:j+1].copy()
                copy_move(y,0,code)
                states.add(tuple(y[0,2:4]>0))
                worst=max(worst,abs(target(y[0],d)-target(ref,d)))
                err=max(err,np.max(np.abs(np.array(forward(y[0],d)[:5])-forward(ref,d)[:5])))
                count+=1
            assert len(states)==4
    # A half-turn is not the same operation.
    for ref in origin:
        y=ref.copy()
        y[2]-=180.
        wrong=max(wrong,abs(target(y,d)-target(ref,d)))
    assert worst<1.e-6 and err<1.e-6 and wrong>1.e-3
    return [i,k,ss,N,count,worst,err,wrong]


def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    data={i:problem(root,i) for i in IDS}
    events=[]
    controls=[]
    starts=[]
    limit=400000
    for i in IDS:
        r,_,d=data[i]
        for k in range(8):
            center,origin=prepare(data[i],i,k)
            starts.append([i,k,*seeds(i,k),*center])
            z=check_witness(r,d,origin,seeds(i,k)[3],limit)
            assert len(z)==29
            events.append([i,k,limit,*z])
            if k==0:
                controls.append(consistency(data[i],i,origin,k))
            print("boundary",i,k,*z[:7],flush=True)
    label="pilot rep limit sweep proposal walker partner accepted_mask asymmetric_proposals "
    label+="prior_accepts stretch_factor log_u log_ratio log_ratio_check "
    label+=" ".join(p+"_"+u for p in ("current","partner","candidate") for u in ORDER.split())
    write(out/"first.csv",label,events)
    write(out/"controls.csv","pilot rep sweeps walkers copy_checks log_error coordinate_error half_turn_max",controls)
    write(out/"starts.csv","pilot rep cloud pilot_run restart stretch proposals extra "+ORDER,starts)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
