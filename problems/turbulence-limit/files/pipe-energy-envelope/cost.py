"""Conditional budget of a stationary incompressible periodic pipe.
Archive quantities are treated as fixed data under explicit conventions.
All costs used for bounds are integer multiples of 2^-34.
"""
from fractions import Fraction as F
from pathlib import Path
import csv
import hashlib
import io
import sys
import zipfile
import h5py
import numpy as np
from enclosure import (lower,PI_HIGH,UNIT,nominal,certify,log_bounds,mean_cost,
                       ceil_root,enclosing_peak)


def rows(root,name):
    with (root/(name+".csv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save(root,name,data):
    root.mkdir(exist_ok=True,parents=True)
    with (root/(name+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def ceil_print(v,digits=6):
    base=10**digits
    return (-((-v.numerator*base)//v.denominator))/base


def per_component(h,key,r,intervals,scale_t,scale_z):
    # Only the strictly positive bins are used. The no-slip wall is exact.
    M=h["E"+key+"_kt"][1:].T.copy()
    N=h["E"+key+"_kz"][1:].T.copy()
    assert M.shape[0]==N.shape[0]==len(r)
    M[-1]=N[-1]=0.
    assert M.dtype==N.dtype==np.float64 and M.min()>=0 and N.min()>=0
    m=np.arange(1,M.shape[1]+1,dtype=float)-(key!="zz")
    k=lower(np.arange(1,N.shape[1]+1,dtype=float)/5)
    x=np.broadcast_to(m,(len(r)-1,len(m)))
    y=lower(r[:-1,None]*k[None,:])
    L=np.log1p(np.diff(r)/r[:-1])
    grid=np.array([.125,.25,.5,.75,.875])
    options=[]
    for e in grid:
        v=np.full(len(L),e)
        options.append(nominal(M,x,L,v,scale_t)+nominal(N,y,L,1-v,scale_z))
    idx=np.argmax(options,axis=0)
    alpha=grid[idx]
    theta=certify(M,x,intervals,alpha,scale_t)
    axial=certify(N,y,intervals,1-alpha,scale_z)
    naive=np.max(options,axis=0)
    assert (theta+axial<=naive*UNIT+1).all()
    zero=np.zeros_like(x[:,:1])
    pure_m=certify(M,zero,intervals,np.ones(len(L)),scale_t)
    pure_n=certify(N,zero,intervals,np.ones(len(L)),scale_z)
    pure=np.maximum(pure_m,pure_n)
    return dict(alpha=alpha,theta=theta,axial=axial,radial=pure,raw=naive,
                half=options[2],combined=np.maximum(pure,theta+axial))


def profile(archive,c):
    def read(key):
        return np.loadtxt(io.BytesIO(archive.read("PIPE_Re"+c+"_"+key+".dat")))[::-1]
    p,b=read("MEAN"),read("RMS")
    assert np.array_equal(p[:,:3],b[:,:3]) and p[-1,5]==0
    return p


def process(folder,src,desc,points):
    c=desc["case"]
    path=folder/("Retau_"+c+".zip")
    assert hashlib.sha256(path.read_bytes()).hexdigest()==desc["zip_sha256"]
    with zipfile.ZipFile(path) as archive:
        p=profile(archive,c)
        with h5py.File(io.BytesIO(archive.read("Pipe_Re"+c+"_energy_spectra.h5")),"r") as h:
            r=h["R"][:].ravel()
            u=F(float(h["u_tau"][0,0]))
            n=int(h["Nz"][0,0])
            rb=int(h["Reb"][0,0])
            assert rb==int(desc["Reb"]) and n==int(desc["n"])
            assert r[-1]==1. and r[0]>0 and np.all(np.diff(r)>0)
            assert abs(r-p[:,0]).max()<5.1e-8
            assert np.array_equal(h["kt"][:].ravel(),np.arange(int(desc["t"])))
            assert np.max(abs(h["kz"][:].ravel()-np.arange(n//2)/5))<3.e-13
            lengths=[log_bounds(float(x),float(y)) for x,y in zip(r,r[1:])]
            d0=mean_cost(p[:,5],lengths)
            d1=mean_cost(p[:,5],lengths,F(1,2000))
            scale_t=1/(u*u)
            scale_z=scale_t*2*n/(n-1)/PI_HIGH**2
            sets={}
            for key in ["rr","tt","zz"]:
                sets[key]=per_component(h,key,r,lengths,scale_t,scale_z)
    ix=np.flatnonzero((p[:,2]>=5)&(p[:,2]<=40))
    ids=[len(p)-1-j for j in ix]
    z={int(t["index0"]):F(t["upper_hi_exact"]) for t in points if t["case"]==c}
    assert set(z)==set(ids)
    # j and j+1 carry indices len(p)-1-j and len(p)-2-j in profile order.
    mask=(np.arange(len(r)-1)>=min(ix))&(np.arange(len(r)-1)<max(ix))
    proof=[]
    for j,(a,b) in enumerate(lengths):
        row=dict(case=c,shell=j,r_lo=r[j],r_hi=r[j+1],mean=int(d0[j]),
                 in_window=int(mask[j]))
        for key,x in sets.items():
            for name in ("alpha","theta","axial","radial","combined"):
                row[key+"_"+name]=x[name][j]
        proof.append(row)
    def total(terms):
        return sum(map(int,terms))
    radial=sum(total(v["radial"]) for v in sets.values())
    both=sum((v["combined"] for v in sets.values()))
    fluct=total(both)
    low=total(d0)+fluct
    assert 0<low<rb*UNIT
    nominal_total=sum(np.maximum(v["raw"],v["radial"]/UNIT).sum() for v in sets.values())
    summary=dict(case=c,ReTau=desc["ReTau"],Reb=rb,rings=len(r),SHA256=desc["zip_sha256"],
                 mean=total(d0)/UNIT,radial=radial/UNIT,
                 split_half=sum(v["half"].sum() for v in sets.values()),
                 nominal=nominal_total,rigorous_fluctuation=fluct/UNIT,
                 cost_units=low,total_lower=low/UNIT,share=low/UNIT/rb,
                 remainder=rb-low/UNIT,zz=total(sets["zz"]["combined"])/UNIT,
                 rr=total(sets["rr"]["combined"])/UNIT,tt=total(sets["tt"]["combined"])/UNIT)
    gaps=[]
    for name,used in [("full",low),("nominal_mean",total(d0)),
                      ("radial",total(d0)+radial),("near",total(d0)+total(both[mask])),
                      ("perturb_mean",total(d1)+fluct),("none",0)]:
        extra=F(rb*UNIT-used,UNIT)
        for j in ix[:-1]:
            a,b=len(p)-1-j,len(p)-2-j
            maxval,added=enclosing_peak(z[a],z[b],lengths[j][1],extra)
            gaps.append(dict(case=c,rule=name,left_index0=int(b),right_index0=int(a),
                             y0=p[j+1,2],y1=p[j,2],budget_units=int(extra*UNIT),
                             log_length_hi=ceil_print(lengths[j][1],15),
                             endpoint_hi=ceil_print(max(z[a],z[b])),
                             variance_hi=ceil_print(maxval),invisible_hi=ceil_print(added)))
    print(c,summary["share"],summary["remainder"],summary["nominal"]-fluct/UNIT,
          "peak",max(v["variance_hi"] for v in gaps if v["rule"]=="full"),flush=True)
    return summary,proof,gaps


def run(folder,pri,out):
    points=rows(pri,"intervals")
    summary,proof,gaps=[],[],[]
    for s in rows(pri,"series"):
        a,b,c=process(folder,pri,s,points)
        summary.append(a)
        proof.extend(b)
        gaps.extend(c)
        save(out,"costs",summary)
        save(out,"shells",proof)
        save(out,"gaps",gaps)
    assert len(gaps)==6*(205-5)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(*[Path(t) for t in sys.argv[1:4]])
