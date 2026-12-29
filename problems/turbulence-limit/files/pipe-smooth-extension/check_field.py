"""Check the radial hypotheses and the local interpolation operators.
Use after regenerating the joint marginal certificates. No network.
"""
from collections import Counter
import csv
from fractions import Fraction as F
import hashlib
import io
import math
from pathlib import Path
import sys
import zipfile

import h5py
import numpy as np
from lift import local,slope,back


def rows(root,name):
    with (root/(name+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def save(root,name,items):
    root.mkdir(parents=True,exist_ok=True)
    with (root/(name+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(items)


def wall_basis(rad,j):
    # Unit axial value at one radius, m=k=0. Evaluate axial velocity at r=1/2.
    # This is a conditioning diagnostic only, not a sample from a pipe archive.
    s=F(1,4)
    b=rad[j]**2
    t=-F(1,8)/b*(s-b)**2
    first=2/(s-b)
    second=-2/(s-b)**2
    for i,a in enumerate(list(rad)+[F(1)]):
        if i==j:
            continue
        order=3 if i<len(rad) else 4
        y=a*a
        t*=((s-y)/(b-y))**order
        first+=order/(s-y)
        second-=order/(s-y)**2
    value=-4*t*(s*(first**2+second)+first)
    assert value
    k=(value.numerator.bit_length()-value.denominator.bit_length())*30103//100000
    while abs(value)<F(10)**k:
        k-=1
    while abs(value)>=F(10)**(k+1):
        k+=1
    assert F(10)**k<=abs(value)<F(10)**(k+1)
    return k


def verify_rings(rad,nt,nz):
    # Two unit inputs at the corner, three for each of six nonzero bins.
    count=0
    for i,a in enumerate(rad):
        g=slope(rad,i,0)
        for m,j in [(0,0),(1,0),(0,1),(1,1),(nt-1,0),(0,nz-1),(nt-1,nz-1)]:
            k=F(j,5)
            h=slope(rad,i,m)
            assert h==g+m/a
            for v in ((1,0,0),(0,1,0),(0,0,1)):
                if m==j==0 and v[0]:
                    continue
                value=local(a,m,k,v,h)
                got=back(a,m,k,h,value)
                assert got==tuple((t,F(0)) for t in v)
                count+=1
    return count


def unseen(rad,j,case):
    left,right=sorted((rad[j],rad[j+1]))
    u=(left**2+right**2)/2
    assert left**2<u<right**2<1 and all(x*x!=u for x in rad)
    rate=1/(2*u)+2/(1-u)+sum(1/abs(u-a*a) for a in rad)
    q=math.ceil(rate)
    out=[]
    for factor in (1,10,100,1000):
        L=factor*q
        # A mode of cross-sectional mean square 10^-6 contributes MORE
        # than L / 5,000,000 (L / 2,000,000 if L>=10D) at the chosen point.
        lower=F(L,5_000_000 if factor==1 else 2_000_000)
        ratio=math.log1p(float((right-left)/left))
        out.append(dict(case=case,lo=float(left),hi=float(right),s0=str(u),
                        r0=math.sqrt(float(u)),D=float(rate),factor=factor,
                        L=L,power=L*L,variance_floor=float(lower),
                        radial_cost_floor=8*float(lower)/ratio))
    return out


def run(raw,certs,out):
    tables=rows(certs,"series")
    intervals=rows(certs,"intervals")
    cases=rows(certs,"certificates")
    windows=[]
    hidden=[]
    for table in tables:
        name=table["case"]
        path=raw/("Retau_"+name+".zip")
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest==table["zip_sha256"]
        with zipfile.ZipFile(path) as z:
            profile=np.loadtxt(io.BytesIO(z.read("PIPE_Re"+name+"_RMS.dat")))
            with h5py.File(io.BytesIO(z.read("Pipe_Re"+name+"_energy_spectra.h5")),"r") as h:
                r=h["R"][:].ravel()[::-1]
                t=h["kt"][:].ravel()
                k=h["kz"][:].ravel()
                length=float(h["Lz"][0,0])
                assert len(t)==int(table["t"]) and len(k)==int(table["n"])//2
                assert np.array_equal(t,np.arange(len(t)))
                assert abs(length-10*math.pi)<1.e-12
                err=float(abs(k-np.arange(len(k))/5).max())
                assert err<3.e-13
        idx=np.flatnonzero((profile[:,2]>=5)&(profile[:,2]<=40))
        assert list(idx)==[int(u["index0"]) for u in intervals if u["case"]==name]
        cert=[row for row in cases if row["case"]==name]
        assert len(cert)==4*len(idx)==int(table["n_cert"])
        assert Counter(int(v["index0"]) for v in cert)==Counter({i:4 for i in idx})
        assert all(int(v["left"])+int(v["right"])>=2**46 for v in cert)
        radii=[F(float(r[i])) for i in idx]
        assert 1>radii[0] and radii[-1]>0
        assert all(a>b for a,b in zip(radii,radii[1:]))
        top=int(np.argmax(profile[idx,5]))
        assert idx[top]==int(table["index_profile_peak0"])
        count=verify_rings(radii,len(t),len(k))
        amp=wall_basis(radii,top)
        print(name,"traces",count,"log10 impulse floor",amp,flush=True)
        hidden.extend(unseen(radii,top,name))
        windows.append(dict(case=name,SHA256=digest,ReTau=table["ReTau"],Reb=table["Reb"],
                            rings=len(idx),certificates=len(cert),smallest_r=float(min(radii)),
                            largest_r=float(max(radii)),smallest_gap=float(min(a-b for a,b in zip(radii,radii[1:]))),
                            max_m=len(t)-1,max_j=len(k)-1,max_k_roundoff=err,
                            degree_s=3*len(idx)+3,unit_tests=count,
                            profile_peak_index0=int(idx[top]),log10_unit_floor=amp))
    assert len(tables)==5 and sum(t["unit_tests"] for t in windows)==4100
    assert sum(t["certificates"] for t in windows)==820
    save(out,"rings",windows)
    save(out,"between",hidden)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    run(*[Path(s) for s in sys.argv[1:4]])
